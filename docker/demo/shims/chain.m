% Pose of the last body and its geometric Jacobian [rotation; translation], base frame.
% Each row of the table is [a, alpha, d, theta] in the modified DH convention.
function [T, J] = chain (table, q)
  n = rows (table);
  T = eye (4);
  origin = zeros (3, n);
  axis = zeros (3, n);
  for i = 1:n
    ca = cos (table(i,2));
    sa = sin (table(i,2));
    ct = cos (q(i));
    st = sin (q(i));
    T = T * [ct, -st, 0, table(i,1);
             st*ca, ct*ca, -sa, -table(i,3)*sa;
             st*sa, ct*sa, ca, table(i,3)*ca;
             0, 0, 0, 1];
    axis(:,i) = T(1:3,3);
    origin(:,i) = T(1:3,4);
  end
  if (nargout > 1)
    r = T(1:3,4) - origin;
    J = [axis; axis([2 3 1],:) .* r([3 1 2],:) - axis([3 1 2],:) .* r([2 3 1],:)];
  end
end
