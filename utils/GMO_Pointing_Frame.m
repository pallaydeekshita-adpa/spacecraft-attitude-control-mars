function [RcN, omega_RcN] = GMO_Pointing_Frame(rN_LMO, rN_GMO, RcN_prev)
% GMO_POINTING_FRAME  Compute DCM and angular velocity for GMO-pointing (comm) mode.
%
%   [RcN, omega_RcN] = GMO_Pointing_Frame(rN_LMO, rN_GMO, RcN_prev)
%
%   In communication mode, the antenna axis (-b1) points toward the GMO mother
%   spacecraft. The reference frame Rc is constructed from the line-of-sight
%   vector between the two spacecraft:
%
%       delta_r = rN_GMO - rN_LMO   (vector from LMO to GMO)
%       r1_hat  = -delta_r / |delta_r|   (antenna points toward GMO = -r1)
%       r2_hat  = (delta_r x n3) / |delta_r x n3|
%       r3_hat  = r1_hat x r2_hat
%
%   Angular velocity is computed numerically from the DCM kinematic equation:
%       [C_dot] = -[omega~] * [C]
%   Rearranging:  [omega~_RcN]_Rc = -[C_dot] * [C]^T
%   Then transform to inertial: omega_RcN_N = [RcN]^T * omega_RcN_Rc
%
%   Note: This uses a first-order finite difference (dt = 1 s) to compute
%   RcN_dot from the previous timestep's DCM (RcN_prev).
%
%   Inputs:
%       rN_LMO   - Inertial position of LMO spacecraft [km], 3x1
%       rN_GMO   - Inertial position of GMO spacecraft [km], 3x1
%       RcN_prev - RcN from the previous timestep (3x3), used for finite diff
%
%   Outputs:
%       RcN      - 3x3 DCM mapping inertial N to comm-pointing frame Rc
%       omega_RcN - Angular velocity of Rc w.r.t. N, expressed in N [rad/s]

% Step 1: Construct the reference frame unit vectors
delta_r = rN_GMO - rN_LMO;
r1_hat  = -delta_r / norm(delta_r);          % points from GMO toward LMO (antenna direction)
n3      = [0; 0; 1];
r2_hat  = cross(delta_r, n3) / norm(cross(delta_r, n3));
r3_hat  = cross(r1_hat, r2_hat);

% Step 2: Assemble [RcN] -- rows are Rc frame unit vectors in inertial components
RcN = [r1_hat, r2_hat, r3_hat]';

% Step 3: Numerically compute RcN_dot using first-order finite difference (dt = 1 s)
RcN_dot = (RcN - RcN_prev) / 1;

% Step 4: Extract angular velocity from the kinematic relation [C_dot] = -[omega~]*[C]
%   => [omega~]_Rc = -[C_dot]*[C]^T
omega_tilde_Rc = -RcN_dot * RcN';

% Step 5: Extract omega components from the skew-symmetric matrix
%   [omega~] = [ 0   -w3   w2 ]
%              [ w3   0   -w1 ]
%              [-w2   w1   0  ]
w1 = omega_tilde_Rc(3, 2);
w2 = omega_tilde_Rc(1, 3);
w3 = omega_tilde_Rc(2, 1);

% Step 6: Transform from Rc frame to inertial N frame
omega_RcN = RcN' * [w1; w2; w3];

end
