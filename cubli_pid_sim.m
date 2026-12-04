% CLOSED-LOOP 1D CUBLI SIMULATION
% A square balancing on one corner, with a reaction wheel at its center.
% Controlled by a PID controller on the tilt angle, solved with ode45.
%
% Sign conventions:
%   theta     = angle of the corner-to-center diagonal from vertical (rad)
%   phi_dot   = wheel speed RELATIVE to the frame (rad/s)
%   tau_m     = motor torque applied to the wheel by the frame
%   The frame feels the reaction torque -tau_m.

clc; clear; close all;

%% 1. PHYSICAL PARAMETERS

p.gravity   = 9.81;     % m/s^2
p.mass      = 0.8;      % TOTAL mass: frame + wheel + motor (kg)
p.side      = 0.15;     % Square side length L (m)
p.Iw        = 0.001;    % Wheel spin inertia about its own axis (kg*m^2)
p.wheelFric = 1e-4;     % Wheel bearing viscous friction b (N*m*s/rad)
p.pivotFric = 0;        % Corner pivot damping c (N*m*s/rad), optional

% Derived geometry / inertia
p.length  = p.side/sqrt(2);                 % corner-to-center distance l
p.Icenter = p.mass*p.side^2/6;              % thin square plate estimate about its center,
                                            % EXCLUDING wheel spin inertia (replace with CAD)
p.I1      = p.Icenter + p.mass*p.length^2;  % inertia about the pivot corner (parallel axis)
p.mgl     = p.mass*p.gravity*p.length;

fprintf('Unstable pole: +/- %.2f rad/s\n', sqrt(p.mgl/p.I1));

%% 2. CONTROLLER PARAMETERS

% Design from the linearized plant I1*theta_ddot = mgl*theta + u:
%   closed loop: I1 s^2 + Kd s + (Kp - mgl) = 0
wn   = 15;      % desired natural frequency (rad/s)
zeta = 0.8;     % desired damping ratio
p.Kp = p.I1*wn^2 + p.mgl;   % must exceed mgl or it can't stabilize
p.Kd = 2*zeta*p.I1*wn;
p.Ki = 2;                   % small integral gain (rejects constant disturbances)

% Derivative filter bandwidth (rad/s). Keep well above wn to limit phase lag.
p.filterBandwidth = 100;

% Motor torque limits (N*m)
T_sat = 1;
p.maxTorque =  T_sat;
p.minTorque = -T_sat;

% Desired angle (balance point)
p.q_star = 0;

% Ideal PID closed-loop poles (b = 0, c = 0, no derivative filter):
%   I1 s^3 + Kd s^2 + (Kp - mgl) s + Ki = 0
clPoles = roots([p.I1, p.Kd, p.Kp - p.mgl, p.Ki]);
fprintf('Closed-loop poles (ideal PID, rad/s):\n');
for k = 1:length(clPoles)
    re = real(clPoles(k));
    im = imag(clPoles(k));
    if abs(re) < 1e-9, re = 0; end
    if abs(im) < 1e-9
        fprintf('  %.4f\n', re);
    else
        fprintf('  %.4f %+.4fi\n', re, im);
    end
end

%% 3. INITIAL CONDITIONS

% State vector:
%   x(1) = theta          (tilt angle)
%   x(2) = theta_dot
%   x(3) = phi_dot        (wheel speed relative to frame)
%   x(4) = z              (filtered error derivative)
%   x(5) = e_int          (integral of error)

q0     = 20*(pi/180);   % initial tilt (rad)
initialState = [q0; 0; 0; 0; 0];

%% 4. SIMULATION

t = linspace(0, 5, 1000);
opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
[~, x] = ode45(@(t,x) cubliDynamics(x,p), t, initialState, opts);

%% 5. EXTRACT RESULTS

q       = x(:,1);
q_dot   = x(:,2);
phi_dot = x(:,3);
phi     = cumtrapz(t(:), phi_dot);   % wheel angle relative to frame (for animation)

tau = zeros(length(t),1);
for k = 1:length(t)
    tau(k) = calculateController(x(k,:).', p);
end

%% 6. PLOT RESULTS

figure(1)
subplot(2,2,1); plot(t, q*180/pi, 'LineWidth', 2); grid on;
ylabel('Angle (deg)'); title('Cubli Tilt Angle');
subplot(2,2,2); plot(t, q_dot, 'LineWidth', 2); grid on;
ylabel('Angular velocity (rad/s)'); title('Cubli Angular Velocity');
subplot(2,2,3); plot(t, tau, 'LineWidth', 2); grid on;
xlabel('Time (s)'); ylabel('Torque (N*m)'); title('Motor Torque \tau_m');
subplot(2,2,4); plot(t, phi_dot*60/(2*pi), 'LineWidth', 2); grid on;
xlabel('Time (s)'); ylabel('Wheel speed (RPM)'); title('Wheel Speed (relative)');

%% 7. ANIMATION
% (Placed BEFORE the local functions: in a MATLAB script, functions must
%  come at the end of the file.)

figure(2)
L   = p.side;
lim = 1.2*sqrt(2)*L;
rw  = 0.3*L;                          % wheel drawing radius
hSq    = patch(0,0,[0.7 0.85 1], 'LineWidth', 2); hold on;
hSpoke = plot(0,0,'k-','LineWidth',2);
hWheel = plot(0,0,'k-','LineWidth',1);
plot(0,0,'ro','MarkerSize',10,'MarkerFaceColor','r');   % pivot corner
axis equal; axis([-lim lim -0.1*lim lim]); grid on;
xlabel('x (m)'); ylabel('y (m)');
circ = linspace(0, 2*pi, 40);

for k = 1:4:length(t)
    th = q(k);
    % Square vertices: pivot corner, adjacent corner, opposite corner, adjacent corner
    P = [0, 0;
         L*sin(th+pi/4),     L*cos(th+pi/4);
         sqrt(2)*L*sin(th),  sqrt(2)*L*cos(th);
         L*sin(th-pi/4),     L*cos(th-pi/4)];
    c = [p.length*sin(th), p.length*cos(th)];      % center (wheel axis)

    alpha = th + phi(k);                            % wheel absolute angle
    set(hSq, 'XData', P(:,1), 'YData', P(:,2));
    set(hWheel, 'XData', c(1) + rw*cos(circ), 'YData', c(2) + rw*sin(circ));
    set(hSpoke, 'XData', c(1) + [0, rw*sin(alpha)], ...
                'YData', c(2) + [0, rw*cos(alpha)]);
    title(sprintf('t = %.2f s', t(k)));
    drawnow;
end

%% =========================================================
%  FUNCTION 1: CUBLI DYNAMICS
%  =========================================================

function dx = cubliDynamics(x, p)

    % Extract states
    q       = x(1);
    q_dot   = x(2);
    phi_dot = x(3);
    z       = x(4);

    % Controller output (motor torque on the wheel) and anti-windup info
    [tau_m, ~, saturated, u_raw] = calculateController(x, p);

    % Frame: I1*q_ddot = m*g*l*sin(q) - c*q_dot - tau_m + b*phi_dot
    q_dot_dot = (p.mgl*sin(q) ...
                 - p.pivotFric*q_dot ...
                 - tau_m ...
                 + p.wheelFric*phi_dot) / p.I1;

    % Wheel: Iw*(q_ddot + phi_ddot) = tau_m - b*phi_dot
    phi_dot_dot = (tau_m - p.wheelFric*phi_dot)/p.Iw - q_dot_dot;

    % Controller error derivative and filter state
    error = p.q_star - q;
    e_dot = -q_dot;
    z_dot = p.filterBandwidth*(e_dot - z);

    % Integral state with simple anti-windup (stop integrating while
    % saturated and the unsaturated command is still pushing further out)
    if saturated && sign(u_raw) == sign(error)
        e_int_dot = 0;
    else
        e_int_dot = error;
    end

    dx = [q_dot;
          q_dot_dot;
          phi_dot_dot;
          z_dot;
          e_int_dot];
end

%% =========================================================
%  FUNCTION 2: PID CONTROLLER
%  =========================================================

function [tau_m, u_sat, saturated, u_raw] = calculateController(x, p)
    % Desired torque ON THE FRAME (same convention as the pendulum code:
    % positive torque increases theta):
    %   u = Kp*e + Ki*integral(e) + Kd*filtered(e_dot)
    % The wheel motor must apply the opposite torque to the wheel:
    %   tau_m = -u   (the frame feels the reaction -tau_m = +u)

    angle           = x(1);
    controllerState = x(4);   % filtered derivative
    errorIntegral   = x(5);

    error = p.q_star - angle;

    u_raw = p.Kp*error + p.Ki*errorIntegral + p.Kd*controllerState;

    tau_m_raw = -u_raw;
    tau_m     = max(min(tau_m_raw, p.maxTorque), p.minTorque);
    saturated = (tau_m ~= tau_m_raw);
    u_sat     = -tau_m;
end
