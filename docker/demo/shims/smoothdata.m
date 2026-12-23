% Stand-in for smoothdata (D, 1, 'gaussian', w): Gaussian weighted moving mean down the
% columns, standard deviation w/5, window cut at both ends (documented behaviour of MATLAB).
function S = smoothdata (D, dim, method, w)
  if (dim != 1 || ! strcmp (method, 'gaussian') || mod (w, 2) == 0)
    error ('smoothdata: only the call used by generateJointDemo.m is supported');
  end
  half = (w - 1) / 2;
  n = rows (D);
  S = zeros (size (D));
  for row = 1:n
    k = max (1, row - half):min (n, row + half);
    g = exp (-0.5 * ((k - row) / (w / 5)) .^ 2);
    S(row,:) = g * D(k,:) / sum (g);
  end
end
