% Rotation matrices (3 x 3 x N) of unit quaternions [w x y z], one in each row.
function R = quat2rotm (q)
  q = q ./ sqrt (sum (q .^ 2, 2));
  R = zeros (3, 3, rows (q));
  for i = 1:rows (q)
    w = q(i,1);
    v = q(i,2:4)';
    R(:,:,i) = (w^2 - v' * v) * eye (3) + 2 * (v * v') + 2 * w * skew3 (v);
  end
end

function S = skew3 (v)
  S = [0, -v(3), v(2); v(3), 0, -v(1); -v(2), v(1), 0];
end
