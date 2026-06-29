function sigma = C2MRP(C)
% C2MRP  Convert Direction Cosine Matrix to Modified Rodrigues Parameters.
%
%   SIGMA = C2MRP(C) converts the 3x3 DCM C into the corresponding 3x1
%   MRP vector SIGMA, chosen such that |SIGMA| <= 1 (principal set).
%
%   Method: DCM -> Euler parameters (quaternion) via Sheppard's method,
%   then Euler parameters -> MRP via:
%       sigma_i = beta_i / (1 + beta_0)   for i = 1, 2, 3
%
%   Reference: Schaub & Junkins, Analytical Mechanics of Space Systems, 4th ed.

% Step 1: DCM to Euler parameters (quaternion) using Sheppard's method.
% Avoids division by near-zero values by selecting the largest component.
b2(1) = (1 + trace(C))          / 4;   % beta_0^2
b2(2) = (1 + 2*C(1,1) - trace(C)) / 4; % beta_1^2
b2(3) = (1 + 2*C(2,2) - trace(C)) / 4; % beta_2^2
b2(4) = (1 + 2*C(3,3) - trace(C)) / 4; % beta_3^2

[~, idx] = max(b2);

switch idx
    case 1
        b0 = sqrt(b2(1));
        b1 = (C(2,3) - C(3,2)) / (4*b0);
        b2c = (C(3,1) - C(1,3)) / (4*b0);
        b3 = (C(1,2) - C(2,1)) / (4*b0);
    case 2
        b1 = sqrt(b2(2));
        b0 = (C(2,3) - C(3,2)) / (4*b1);
        b2c = (C(1,2) + C(2,1)) / (4*b1);
        b3 = (C(3,1) + C(1,3)) / (4*b1);
    case 3
        b2c = sqrt(b2(3));
        b0 = (C(3,1) - C(1,3)) / (4*b2c);
        b1 = (C(1,2) + C(2,1)) / (4*b2c);
        b3 = (C(2,3) + C(3,2)) / (4*b2c);
    case 4
        b3 = sqrt(b2(4));
        b0 = (C(1,2) - C(2,1)) / (4*b3);
        b1 = (C(3,1) + C(1,3)) / (4*b3);
        b2c = (C(2,3) + C(3,2)) / (4*b3);
end

% Enforce short rotation convention: b0 >= 0
if b0 < 0
    b0 = -b0; b1 = -b1; b2c = -b2c; b3 = -b3;
end

% Step 2: Euler parameters to MRP (principal set: |sigma| <= 1)
sigma = [b1; b2c; b3] / (1 + b0);

end
