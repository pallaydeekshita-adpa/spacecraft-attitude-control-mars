function [RsN, omega_RsN] = Sun_Pointing_Frame()
% SUN_POINTING_FRAME  Return DCM and angular velocity for sun-pointing mode.
%
%   [RsN, omega_RsN] = Sun_Pointing_Frame()
%
%   In power mode, the nanosatellite orients its solar panels (aligned with
%   the +b3 body axis) toward the sun. The sun is assumed to lie along the
%   +n2 inertial axis throughout the mission.
%
%   The sun-pointing reference frame Rs is defined as:
%       r1_hat = -n1   (r1 points away from sun direction)
%       r2_hat = +n3
%       r3_hat = +n2   (solar panel normal points toward sun = +n2)
%
%   This gives a constant DCM [RsN] since the sun direction does not change
%   relative to the Mars-centered inertial frame on the timescale of this mission.
%
%   Outputs:
%       RsN      - 3x3 DCM mapping inertial N to sun-pointing frame Rs (constant)
%       omega_RsN - Angular velocity of Rs w.r.t. N, expressed in N [rad/s] (zero)

% Constant DCM: rows are [r1, r2, r3] expressed in inertial components
RsN = [-1  0  0;
        0  0  1;
        0  1  0];

% No rotation of the sun-pointing frame relative to inertial
omega_RsN = [0; 0; 0];

end
