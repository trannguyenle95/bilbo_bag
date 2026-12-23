% csvread (name, first_row): GNU Octave needs the first column too.
function D = csvread (name, row, column)
  if (nargin < 2)
    row = 0;
  end
  if (nargin < 3)
    column = 0;
  end
  D = dlmread (file_in_loadpath (name), ',', row, column);
end
