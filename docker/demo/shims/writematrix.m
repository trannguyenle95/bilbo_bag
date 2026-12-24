% Stand-in for writematrix: comma separated, 15 significant digits as in MATLAB.
function writematrix (M, name)
  dlmwrite (name, M, 'delimiter', ',', 'precision', '%.15g');
end
