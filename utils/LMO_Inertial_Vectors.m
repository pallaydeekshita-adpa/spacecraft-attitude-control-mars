function [rN_LMO, vN_LMO] = LMO_Inertial_Vectors(r_LMO, w_LMO, q)
% LMO_INERTIAL_VECTORS  Compute inertial position and velocity of the LMO spacecraft.
%
%   [rN_LMO, vN_LMO] = LMO_Inertial_Vectors(r_LMO, w_LMO, q)
%
%   For a circular orbit, the position and velocity in the Hill frame H are:
%       r_H = [r; 0; 0]
%       v_H = [0; r*theta_dot; 0]
%
%   These are mapped to the inertial frame N using the 3-1-3 DCM:
%       r_N = [HN]^T * r_H
%       v_N = [HN]^T * v_H
%
%   Inputs:
%       r_LMO  - Orbit radius [km]
%       w_LMO  - Orbital speed r*theta_dot [km/s]
%       q      - Current 3-1-3 Euler angles [Omega; i; theta] in radians
%
%   Outputs:
%       rN_LMO - Inertial position vector [km], 3x1
%       vN_LMO - Inertial velocity vector [km/s], 3x1

% Hill frame position and velocity (circular orbit assumption)
r_H = [r_LMO; 0; 0];
v_H = [0; w_LMO; 0];

% DCM from inertial N to Hill frame H: [HN] = Euler3132C(q)
HN = Euler3132C(q);

% Map to inertial frame: r_N = [HN]^T * r_H
rN_LMO = HN' * r_H;
vN_LMO = HN' * v_H;

end
