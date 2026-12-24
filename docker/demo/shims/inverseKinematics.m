% Stand-in for the inverseKinematics object of the Robotics System Toolbox.
% It returns a function handle ik (body, T, weights, q0).
%
% The method is the one MATLAB documents as its default: BFGS on 0.5 e' W e inside the
% joint limits, with projection on the active limits and an Armijo line search. It was
% written from that description and is not MATLAB's code. The arm has 7 joints for 6
% values, so the elbow position depends on the solver: check_dmp.py compares it.
function ik = inverseKinematics (varargin)
  robot = varargin{find (strcmp (varargin, 'RigidBodyTree')) + 1};
  table = robot.Table;
  limits = robot.Limits;
  ik = @(body, T, weights, q0) solve_ik (table, limits, T, weights(:), q0(:));
end

function q = solve_ik (table, limits, goal, w, q)
  n = numel (q);
  q = min (max (q, limits(:,1)), limits(:,2));
  H = eye (n);
  [cost, g] = cost_of (table, goal, w, q);
  for iteration = 1:1500
    active = (q <= limits(:,1) & g > 0) | (q >= limits(:,2) & g < 0);
    free = ! active;
    if (norm (g(free)) < 1e-7 && cost < 1e-12 || norm (g(free)) < 1e-10)
      return;
    end
    step = zeros (n, 1);
    step(free) = -H(free,free) * g(free);
    if (g' * step >= 0)
      H = eye (n);
      step(free) = -g(free);
    end
    gamma = 1;
    while (true)
      q_new = min (max (q + gamma * step, limits(:,1)), limits(:,2));
      [cost_new, g_new] = cost_of (table, goal, w, q_new);
      if (cost_new <= cost + 1e-5 * g' * (q_new - q))
        break;
      end
      gamma = gamma * 0.4;
      if (gamma < 1e-14)
        return;
      end
    end
    s = q_new - q;
    y = g_new - g;
    if (s' * y > 1e-16)
      r = 1 / (s' * y);
      V = eye (n) - r * s * y';
      H = V * H * V' + r * (s * s');
    end
    q = q_new;
    cost = cost_new;
    g = g_new;
  end
end

function [cost, g] = cost_of (table, goal, w, q)
  [T, J] = chain (table, q);
  R = goal(1:3,1:3) * T(1:3,1:3)';
  v = 0.5 * [R(3,2) - R(2,3); R(1,3) - R(3,1); R(2,1) - R(1,2)];
  s = norm (v);
  angle = atan2 (s, (trace (R) - 1) / 2);
  if (s > 1e-12)
    v = v * angle / s;
  end
  e = [v; goal(1:3,4) - T(1:3,4)];
  cost = 0.5 * e' * (w .* e);
  g = -J' * (w .* e);
end
