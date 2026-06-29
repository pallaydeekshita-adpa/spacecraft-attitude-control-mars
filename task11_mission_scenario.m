% =============================================================================
% SPACECRAFT ATTITUDE CONTROL - MARS NANOSATELLITE MISSION SCENARIO
% =============================================================================
% Full mission simulation: 6500 seconds with autonomous mode switching between
%   Mode 1: Sun-Pointing    (power generation - solar panels face sun)
%   Mode 2: Nadir-Pointing  (science mode    - sensor faces Mars)
%   Mode 3: GMO-Pointing    (communication   - antenna faces mother spacecraft)
%
% Spacecraft: Nanosatellite in Low Mars Orbit (LMO)
% Controller: PD attitude control law with MRP feedback
% Integrator: 4th-order Runge-Kutta (RK4), dt = 1 s
%
% Course: ASEN 5010 - Spacecraft Attitude Dynamics and Control
%         University of Colorado Boulder
% Author: Aditi Deekshita Pallay
% =============================================================================

clear; clc; close all;

% Add utils folder to path
addpath('utils');

% -------------------------------------------------------------------------
% SPACECRAFT PARAMETERS
% -------------------------------------------------------------------------
I     = diag([10, 5, 7.5]);   % Inertia tensor [kg*m^2], principal axes
I_inv = inv(I);

% -------------------------------------------------------------------------
% ORBIT PARAMETERS
% -------------------------------------------------------------------------
% Both orbits are circular. 3-1-3 Euler angles: [Omega (RAAN); i (inc); theta (true lat)]
% LMO: nanosatellite in Low Mars Orbit
Euler_LMO_0 = [20; 30; 60];           % [deg] initial 3-1-3 Euler angles
q = deg2rad(Euler_LMO_0);             % [rad]
r_LMO       = 3796.19;                % [km]  orbit radius
theta_dot_LMO = 0.000884797;          % [rad/s] orbit angular rate (= sqrt(mu/r^3))
w_LMO       = theta_dot_LMO * r_LMO; % [km/s] orbital speed

% GMO: mother spacecraft in Geosynchronous Mars Orbit (i=0, equatorial)
Euler_GMO_0 = [0; 0; 250];            % [deg] initial 3-1-3 Euler angles
h = deg2rad(Euler_GMO_0);             % [rad]
r_GMO       = 20424.2;                % [km]  orbit radius
theta_dot_GMO = 0.0000709003;         % [rad/s] orbit angular rate
w_GMO       = theta_dot_GMO * r_GMO; % [km/s] orbital speed

% -------------------------------------------------------------------------
% INITIAL CONDITIONS
% -------------------------------------------------------------------------
sigma_BN_0 = [0.3; -0.4; 0.5];                    % Initial MRP (body w.r.t. inertial)
omega_BN_0 = deg2rad([1.0; 1.75; -2.2]);           % Initial angular velocity [rad/s]

% -------------------------------------------------------------------------
% PD CONTROLLER GAINS
% -------------------------------------------------------------------------
% Gain selection for critically-damped response with decay time tau = 120 s.
% From linearized error dynamics: P = max(2*Iii/tau), K = P^2 / min(Iii)
% (Schaub & Junkins, Section 8.4)
tau = 120;                            % [s] desired decay time constant
P   = max(diag(I)) * (2 / tau);      % Rate gain [N*m*s/rad]
K   = (P^2) / I(2,2);                % Attitude gain [N*m/rad] (uses min inertia)

fprintf('Controller gains: K = %.6f N*m/rad,  P = %.6f N*m*s/rad\n', K, P);

% -------------------------------------------------------------------------
% SIMULATION SETUP
% -------------------------------------------------------------------------
T  = 6500;   % [s] total simulation time
dt = 1;      % [s] timestep

% Initialize state vector X = [sigma_BN (3x1); omega_BN (3x1)]
X = [sigma_BN_0; omega_BN_0];
u = zeros(3,1);

% Pre-allocate history arrays
sigma_BN_hist = zeros(3, T);
omega_BN_hist = zeros(3, T);
sigma_BR_hist = zeros(3, T);
omega_BR_hist = zeros(3, T);
u_hist        = zeros(3, T);
H_hist        = zeros(3, T);
KE_hist       = zeros(1, T);
mode_hist     = zeros(1, T);

% Initialize for GMO pointing finite-difference angular velocity
RcN_prev = zeros(3);

% -------------------------------------------------------------------------
% MAIN SIMULATION LOOP
% -------------------------------------------------------------------------
for i = 1:T

    % --- Extract current state ---
    sigma_BN = X(1:3);
    omega_BN = X(4:6);

    % --- MRP shadow set switching ---
    % Switch to shadow set when |sigma| > 1 to avoid the 360-deg singularity.
    % Shadow set: sigma* = -sigma / |sigma|^2  (same rotation, smaller magnitude)
    if norm(sigma_BN) > 1
        X(1:3)   = -sigma_BN / norm(sigma_BN)^2;
        sigma_BN = X(1:3);
    end

    % --- Propagate orbit angles (circular orbit: theta increases at theta_dot) ---
    q(3) = q(3) + theta_dot_LMO * dt;
    h(3) = h(3) + theta_dot_GMO * dt;

    % --- Compute inertial position vectors ---
    [rN_LMO, vN_LMO] = LMO_Inertial_Vectors(r_LMO, w_LMO, q);
    [rN_GMO, ~]       = GMO_Inertial_Vectors(r_GMO, w_GMO, h);

    % --- Mode selection logic ---
    % Mode 1 (Sun): spacecraft is on the sunlit side (rN_LMO(2) >= 0 means
    %               the +n2 component is positive, i.e., facing the sun)
    % Mode 3 (Comm): angle between LMO and GMO position vectors < 35 deg
    % Mode 2 (Nadir): default science mode on the dark side
    if rN_LMO(2) >= 0
        mode = 1;   % Sun-pointing
    elseif acosd(dot(rN_LMO, rN_GMO) / (norm(rN_LMO) * norm(rN_GMO))) < 35
        mode = 3;   % GMO-pointing (communication)
    else
        mode = 2;   % Nadir-pointing (science)
    end
    mode_hist(i) = mode;

    % --- Compute reference frame for active mode ---
    switch mode
        case 1
            [RN, omega_RN] = Sun_Pointing_Frame();
        case 2
            [RN, omega_RN] = Nadir_Pointing_Frame(rN_LMO, vN_LMO, theta_dot_LMO);
        case 3
            [RN, omega_RN] = GMO_Pointing_Frame(rN_LMO, rN_GMO, RcN_prev);
            RcN_prev = RN;   % Store for next timestep finite difference
    end

    % --- Compute attitude and rate tracking errors ---
    % sigma_BR: MRP of body frame B relative to reference frame R
    % omega_BR: angular velocity error expressed in body frame B
    BN       = MRP2C(sigma_BN);
    BR       = BN * RN';
    sigma_BR = C2MRP(BR);
    omega_BR = omega_BN - BN * omega_RN;

    % --- PD control law ---
    % u = -K * sigma_BR - P * omega_BR
    u = -K * sigma_BR - P * omega_BR;

    % --- Store history ---
    sigma_BN_hist(:, i) = sigma_BN;
    omega_BN_hist(:, i) = omega_BN;
    sigma_BR_hist(:, i) = sigma_BR;
    omega_BR_hist(:, i) = omega_BR;
    u_hist(:, i)        = u;
    H_hist(:, i)        = I * omega_BN;
    KE_hist(i)          = 0.5 * omega_BN' * I * omega_BN;

    % --- RK4 integration of attitude dynamics ---
    k1 = spacecraft_dynamics(X, I, I_inv, u);
    k2 = spacecraft_dynamics(X + 0.5*dt*k1, I, I_inv, u);
    k3 = spacecraft_dynamics(X + 0.5*dt*k2, I, I_inv, u);
    k4 = spacecraft_dynamics(X + dt*k3,     I, I_inv, u);
    X  = X + (dt/6) * (k1 + 2*k2 + 2*k3 + k4);

end

% -------------------------------------------------------------------------
% DISPLAY FINAL RESULTS
% -------------------------------------------------------------------------
fprintf('\nFinal MRP sigma_BN:        [%.6f, %.6f, %.6f]\n', X(1), X(2), X(3));
fprintf('Final angular velocity:    [%.6f, %.6f, %.6f] rad/s\n', X(4), X(5), X(6));

% -------------------------------------------------------------------------
% PLOTS
% -------------------------------------------------------------------------
t = (1:T)';

figure('Name','Spacecraft Pointing History');
plot(t, mode_hist, 'LineWidth', 1.5);
ylim([0 4]);
yticks([1 2 3]);
yticklabels({'Sun Pointing','Nadir Pointing','GMO Pointing'});
xlabel('Time (s)'); ylabel('Mode'); title('Spacecraft Pointing Mode History');
grid on;

figure('Name','MRP Attitude');
plot(t, sigma_BN_hist', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('\sigma');
title('MRP Attitude \sigma_{BN} vs Time');
legend('\sigma_1','\sigma_2','\sigma_3'); grid on;

figure('Name','Angular Rate');
plot(t, omega_BN_hist', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('\omega (rad/s)');
title('Angular Rate \omega_{BN} vs Time');
legend('\omega_1','\omega_2','\omega_3'); grid on;

figure('Name','Attitude Tracking Error');
plot(t, sigma_BR_hist', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('\sigma');
title('MRP Attitude Error \sigma_{BR} vs Time');
legend('\sigma_1','\sigma_2','\sigma_3'); grid on;

figure('Name','Rate Tracking Error');
plot(t, omega_BR_hist', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('\omega (rad/s)');
title('Angular Rate Error \omega_{BR} vs Time');
legend('\omega_1','\omega_2','\omega_3'); grid on;

figure('Name','Control Torque');
plot(t, u_hist', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('Torque (N\cdotm)');
title('Control Torque History vs Time');
legend('\tau_1','\tau_2','\tau_3'); grid on;

figure('Name','Angular Momentum');
plot(t, H_hist', 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('H (kg\cdotm^2/s)');
title('Angular Momentum vs Time');
legend('H_x','H_y','H_z'); grid on;

figure('Name','Kinetic Energy');
plot(t, KE_hist, 'LineWidth', 1.5);
xlabel('Time (s)'); ylabel('KE (J)');
title('Rotational Kinetic Energy vs Time'); grid on;

% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function dXdt = spacecraft_dynamics(X, I, I_inv, u)
% SPACECRAFT_DYNAMICS  Equations of motion for a rigid spacecraft.
%
%   State: X = [sigma_BN (3x1); omega_BN (3x1)]
%
%   Rotational EOM (Euler's equation, no external torques):
%       I * omega_dot = -omega~ * I * omega + u
%
%   MRP kinematic differential equation (Schaub & Junkins, Eq. 3.159):
%       sigma_dot = (1/4) * B(sigma) * omega
%   where B(sigma) = (1 - |sigma|^2)*I3 + 2*[sigma~] + 2*sigma*sigma'

    sigma_BN = X(1:3);
    omega_BN = X(4:6);

    % Angular velocity derivative from Euler's equation
    domega_dt = I_inv * (-skew(omega_BN) * I * omega_BN + u);

    % MRP kinematic equation
    s2        = norm(sigma_BN)^2;
    B         = (1 - s2)*eye(3) + 2*skew(sigma_BN) + 2*(sigma_BN*sigma_BN');
    dsigma_dt = 0.25 * B * omega_BN;

    dXdt = [dsigma_dt; domega_dt];
end

function S = skew(v)
% SKEW  Skew-symmetric (tilde) matrix of a 3-vector.
%   Used for cross products: skew(a)*b = a x b
    S = [ 0,    -v(3),  v(2);
          v(3),  0,    -v(1);
         -v(2),  v(1),  0   ];
end
