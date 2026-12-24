% Stand-in for fillmissing (D, 'next' | 'previous'): fill NaN down the columns.
function D = fillmissing (D, method)
  if (strcmp (method, 'next'))
    D = flipud (fillmissing (flipud (D), 'previous'));
    return;
  end
  for row = 2:rows (D)
    gap = isnan (D(row,:));
    D(row,gap) = D(row-1,gap);
  end
end
