function C = MRP2C(sigma)
% MRP2C  Convert Modified Rodrigues Parameters (MRP) to Direction Cosine Matrix.
%
%   C = MRP2C(SIGMA) returns the 3x3 DCM corresponding to the 3x1 MRP
%   vector SIGMA.
%
%   Formula (Schaub & Junkins, Eq. 3.152):
%
%       C = I + ( 8*[sigma~]^2 - 4*(1 - sigma'*sigma)*[sigma~] ) / (1 + sigma'*sigma)^2
%
%   where [sigma~] is the skew-symmetric (tilde) matrix of sigma.
%
%   MRPs are related to the principal rotation angle Phi and axis e_hat by:
%       sigma = e_hat * tan(Phi/4)
%
%   They are singular at Phi = 360 deg. Use the shadow set (see main scripts)
%   to avoid this singularity.

s1 = sigma(1);
s2 = sigma(2);
s3 = sigma(3);

d1 = sigma' * sigma;          % sigma'*sigma = |sigma|^2
S  = 1 - d1;                  % (1 - |sigma|^2)
d  = (1 + d1)^2;              % denominator: (1 + |sigma|^2)^2

C(1,1) = (4*(2*s1^2 - d1) + S^2) / d;
C(1,2) = (8*s1*s2 + 4*s3*S)      / d;
C(1,3) = (8*s1*s3 - 4*s2*S)      / d;
C(2,1) = (8*s2*s1 - 4*s3*S)      / d;
C(2,2) = (4*(2*s2^2 - d1) + S^2) / d;
C(2,3) = (8*s2*s3 + 4*s1*S)      / d;
C(3,1) = (8*s3*s1 + 4*s2*S)      / d;
C(3,2) = (8*s3*s2 - 4*s1*S)      / d;
C(3,3) = (4*(2*s3^2 - d1) + S^2) / d;

end
