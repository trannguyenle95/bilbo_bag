% Least squares solution of X * H = Y as MATLAB's X = Y / H gives it when H has not full
% rank: QR with column pivoting, and zeros for the columns below the rank tolerance.
% GNU Octave's Y / H gives the solution of least norm, which is another trajectory
% near the two ends for the 80 wide kernels of Opt-DMP.
function X = mrdivide_qr (Y, H)
  [Q, R, p] = qr (H', 0);
  d = abs (diag (R));
  r = sum (d > max (size (H)) * eps (d(1)));
  X = zeros (rows (Y), rows (H));
  X(:,p(1:r)) = (R(1:r,1:r) \ (Q(:,1:r)' * Y'))';
end
