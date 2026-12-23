% Unit quaternions [w x y z] with w >= 0 of rotation matrices (3 x 3 x N).
function q = rotm2quat (R)
  n = size (R, 3);
  q = zeros (n, 4);
  for i = 1:n
    M = R(:,:,i);
    K = [trace(M), M(3,2)-M(2,3), M(1,3)-M(3,1), M(2,1)-M(1,2);
         0, 2*M(1,1)-trace(M), M(1,2)+M(2,1), M(1,3)+M(3,1);
         0, 0, 2*M(2,2)-trace(M), M(2,3)+M(3,2);
         0, 0, 0, 2*M(3,3)-trace(M)];
    K = K + triu (K, 1)';
    [V, D] = eig (K);
    [~, k] = max (diag (D));
    q(i,:) = V(:,k)' * sign (V(1,k) + (V(1,k) == 0));
  end
end
