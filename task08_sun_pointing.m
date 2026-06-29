% =============================================================================
% TASK 8: SUN-POINTING ATTITUDE CONTROL
% =============================================================================
% Simulates PD attitude control driving the spacecraft to align its solar
% panels (+b3 axis) with the sun (+n2 inertial direction) over 400 seconds.
%
% The sun-pointing reference frame Rs is constant (no rotation w.r.t. inertial),
% so omega_RsN = 0. The control law only needs to null sigma_BR and omega_BR.
% =============================================================================

clear; clc; close all;
addpath('utils');

% --- Spacecraft and orbit parameters ---
I     = diag([10, 5, 7.5]);
I_inv = inv(I);

% --- Initial conditions ---
sigma_BN_0 = [0.3; -0.4; 0.5];
omega_BN_0 = deg2rad([1.0; 1.75; -2.2]);

% --- PD gains (critically damped, tau = 120 s) ---
P = max(diag(I)) * (2/120);
K = P^2 / I(2,2);

% --- Simulation ---
T  = 400;
dt = 1;
X  = [sigma_BN_0; omega_BN_0];
u  = zeros(3,1);

sigma_BN_hist = zeros(3,T);
omega_BN_hist = zeros(3,T);
sigma_BR_hist = zeros(3,T);
omega_BR_hist = zeros(3,T);

[RsN, omega_RsN] = Sun_Pointing_Frame();

for i = 1:T
    sigma_BN = X(1:3);
    omega_BN = X(4:6);

    if norm(sigma_BN) > 1
        X(1:3)   = -sigma_BN / norm(sigma_BN)^2;
        sigma_BN = X(1:3);
    end

    % Tracking error
    BN       = MRP2C(sigma_BN);
    sigma_BR = C2MRP(BN * RsN');
    omega_BR = omega_BN - BN * omega_RsN;

    % PD control
    u = -K * sigma_BR - P * omega_BR;

    sigma_BN_hist(:,i) = sigma_BN;
    omega_BN_hist(:,i) = omega_BN;
    sigma_BR_hist(:,i) = sigma_BR;
    omega_BR_hist(:,i) = omega_BR;

    k1 = sc_dynamics(X, I, I_inv, u);
    k2 = sc_dynamics(X + 0.5*dt*k1, I, I_inv, u);
    k3 = sc_dynamics(X + 0.5*dt*k2, I, I_inv, u);
    k4 = sc_dynamics(X + dt*k3,     I, I_inv, u);
    X  = X + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
end

fprintf('Sun-Pointing: K = %.6f, P = %.6f\n', K, P);
fprintf('Final sigma_BN = [%.4f, %.4f, %.4f]\n', X(1), X(2), X(3));

t = 1:T;
figure; plot(t, sigma_BN_hist'); xlabel('Time (s)'); ylabel('\sigma');
title('MRP Attitude \sigma_{BN} - Sun Pointing'); legend('\sigma_1','\sigma_2','\sigma_3'); grid on;

figure; plot(t, sigma_BR_hist'); xlabel('Time (s)'); ylabel('\sigma');
title('MRP Error \sigma_{BR} - Sun Pointing'); legend('\sigma_1','\sigma_2','\sigma_3'); grid on;

figure; plot(t, omega_BN_hist'); xlabel('Time (s)'); ylabel('\omega (rad/s)');
title('Angular Rate \omega_{BN} - Sun Pointing'); legend('\omega_1','\omega_2','\omega_3'); grid on;

figure; plot(t, omega_BR_hist'); xlabel('Time (s)'); ylabel('\omega (rad/s)');
title('Rate Error \omega_{BR} - Sun Pointing'); legend('\omega_1','\omega_2','\omega_3'); grid on;

% --- Local dynamics function ---
function dXdt = sc_dynamics(X, I, I_inv, u)
    sigma = X(1:3); omega = X(4:6);
    S = [ 0,-omega(3),omega(2); omega(3),0,-omega(1); -omega(2),omega(1),0];
    domega = I_inv * (-S * I * omega + u);
    s2 = norm(sigma)^2;
    B  = (1-s2)*eye(3) + 2*skew(sigma) + 2*(sigma*sigma');
    dsigma = 0.25 * B * omega;
    dXdt = [dsigma; domega];
end
function S = skew(v)
    S = [0,-v(3),v(2); v(3),0,-v(1); -v(2),v(1),0];
end
