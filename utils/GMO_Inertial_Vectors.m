function [rN_GMO, vN_GMO] = GMO_Inertial_Vectors(r_GMO, w_GMO, h)
% GMO_INERTIAL_VECTORS  Compute inertial position and velocity of the GMO spacecraft.
%
%   [rN_GMO, vN_GMO] = GMO_Inertial_Vectors(r_GMO, w_GMO, h)
%
%   Identical structure to LMO_Inertial_Vectors but for the mother spacecraft
%   in Geosynchronous Mars Orbit (GMO). The GMO has zero inclination (i = 0),
%   so its motion stays in the Mars equatorial plane.
%
%   Inputs:
%       r_GMO  - Orbit radius [km]
%       w_GMO  - Orbital speed r*theta_dot [km/s]
%       h      - Current 3-1-3 Euler angles [Omega; i; theta] in radians
%
%   Outputs:
%       rN_GMO - Inertial position vector [km], 3x1
%       vN_GMO - Inertial velocity vector [km/s], 3x1

% Hill frame position and velocity (circular orbit assumption)
r_H = [r_GMO; 0; 0];
v_H = [0; w_GMO; 0];

% DCM from inertial N to Hill frame: [HN] = Euler3132C(h)
HN = Euler3132C(h);

% Map to inertial frame
rN_GMO = HN' * r_H;
vN_GMO = HN' * v_H;

end
