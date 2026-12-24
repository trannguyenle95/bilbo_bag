% Small stand-in for rigidBodyTree: a serial chain of revolute joints (modified DH).
classdef rigidBodyTree < handle
  properties
    DataFormat = 'column'
    Table = zeros (0, 4)
    Limits = zeros (0, 2)
  end
  methods
    function addBody (this, body, parent)
      this.Table(end+1,:) = body.Joint.Row;
      this.Limits(end+1,:) = body.Joint.PositionLimits;
    end
    function T = getTransform (this, q, body)
      T = chain (this.Table, q);
    end
    function J = geometricJacobian (this, q, body)
      [~, J] = chain (this.Table, q);
    end
  end
end
