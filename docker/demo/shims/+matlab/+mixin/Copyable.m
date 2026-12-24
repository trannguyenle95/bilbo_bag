% Stand-in for matlab.mixin.Copyable, which GNU Octave does not have.
% copy() makes a new object of the same class and copies every property that can be set.
classdef Copyable < handle
  methods
    function other = copy (this)
      other = feval (class (this), this.numOfDoFs ());
      names = properties (this);
      for i = 1:numel (names)
        try
          other.(names{i}) = this.(names{i});
        catch err
          if (isempty (strfind (err.message, 'onstant')))
            rethrow (err);
          end
        end
      end
    end
  end
end
