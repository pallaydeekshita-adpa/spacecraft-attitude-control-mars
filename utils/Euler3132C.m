function C = Euler3132C(q)
% EULER3132C  Convert 3-1-3 Euler angles to Direction Cosine Matrix (DCM).
%
%   C = Euler3132C(Q) returns the 3x3 DCM for the 3-1-3 Euler angle
%   sequence. Q is a 3x1 vector [Omega; i; theta] in radians, where:
%       Q(1) = Omega  - Right Ascension of Ascending Node (or longitude)
%       Q(2) = i      - Inclination
%       Q(3) = theta  - True latitude (true anomaly + argument of periapsis)
%
%   The DCM maps vectors from the inertial frame N to the orbit/body frame:
%       v_frame = C * v_inertial
%
%   Derivation (Schaub & Junkins, Ch. 3):
%       [HN] = R3(theta) * R1(i) * R3(Omega)
%   where R1, R3 are elementary rotation matrices about axes 1 and 3.

st1 = sin(q(1));  ct1 = cos(q(1));   % Omega
st2 = sin(q(2));  ct2 = cos(q(2));   % i
st3 = sin(q(3));  ct3 = cos(q(3));   % theta

C(1,1) =  ct3*ct1 - st3*ct2*st1;
C(1,2) =  ct3*st1 + st3*ct2*ct1;
C(1,3) =  st3*st2;
C(2,1) = -st3*ct1 - ct3*ct2*st1;
C(2,2) = -st3*st1 + ct3*ct2*ct1;
C(2,3) =  ct3*st2;
C(3,1) =  st2*st1;
C(3,2) = -st2*ct1;
C(3,3) =  ct2;

end
