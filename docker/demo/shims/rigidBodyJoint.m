% Small stand-in for rigidBodyJoint: a revolute joint with a modified DH transform.
classdef rigidBodyJoint < handle
  properties
    Name
    Type
    HomePosition = 0
    PositionLimits = [-pi, pi]
    Row = [0, 0, 0, 0]
  end
  methods
    function this = rigidBodyJoint (name, type)
      this.Name = name;
      this.Type = type;
    end
    function setFixedTransform (this, row, convention)
      if (! strcmp (convention, 'mdh'))
        error ('rigidBodyJoint: only the modified DH convention is supported');
      end
      this.Row = row;
    end
  end
end
