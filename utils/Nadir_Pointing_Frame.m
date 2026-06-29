function [RnN, omega_RnN] = Nadir_Pointing_Frame(rN_LMO, vN_LMO, theta_dot_LMO)
% NADIR_POINTING_FRAME  Compute DCM and angular velocity for nadir-pointing mode.
%
%   [RnN, omega_RnN] = Nadir_Pointing_Frame(rN_LMO, vN_LMO, theta_dot_LMO)
%
%   In science mode, the sensor axis (+b1) points toward Mars center (nadir).
%   The nadir-pointing reference frame Rn is constructed from the Hill frame H
%   via a fixed rotation [RnH]:
%
%       [RnN] = [RnH] * [HN]
%
%   where [RnH] = diag(-1, 1, -1) maps:
%       r1_hat = -ir  (sensor points toward nadir = -radial direction)
%       r2_hat = +it  (along-track)
%       r3_hat = -ih  (negative orbit normal)
%
%   Angular velocity of Rn w.r.t. N is the orbit rate expressed in N:
%       omega_RnN = [HN]^T * [0; 0; theta_dot]
%
%   Inputs:
%       rN_LMO       - Inertial position of LMO spacecraft [km], 3x1
%       vN_LMO       - Inertial velocity of LMO spacecraft [km/s], 3x1
%       theta_dot_LMO - True latitude rate (orbit angular rate) [rad/s]
%
%   Outputs:
%       RnN      - 3x3 DCM mapping inertial N to nadir-pointing frame Rn
%       omega_RnN - Angular velocity of Rn w.r.t. N, expressed in N [rad/s]

% Step 1: Compute Hill frame unit vectors from inertial position and velocity
ir = rN_LMO / norm(rN_LMO);                                   % radial (outward)
ih = cross(rN_LMO, vN_LMO) / norm(cross(rN_LMO, vN_LMO));   % orbit normal
it = cross(ih, ir);                                            % along-track

% Step 2: Assemble [HN] -- rows are Hill frame unit vectors in inertial components
%   [HN] maps inertial vectors to Hill frame: v_H = HN * v_N
HN = [ir, it, ih]';

% Step 3: Fixed rotation from Hill frame to nadir-pointing frame
%   r1 = -ir (nadir), r2 = +it (along-track), r3 = -ih (negative normal)
RnH = [-1  0   0;
        0  1   0;
        0  0  -1];

RnN = RnH * HN;

% Step 4: Angular velocity of Rn w.r.t. N
%   In the Hill frame, the orbit rotates at theta_dot about ih: omega_H = [0; 0; theta_dot]
%   Transform to inertial: omega_RnN = [HN]^T * omega_H
omega_RnN = HN' * [0; 0; theta_dot_LMO];

end
