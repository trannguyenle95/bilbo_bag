% Small stand-in for rigidBody: a name and its joint.
classdef rigidBody < handle
  properties
    Name
    Joint
  end
  methods
    function this = rigidBody (name)
      this.Name = name;
    end
  end
end
