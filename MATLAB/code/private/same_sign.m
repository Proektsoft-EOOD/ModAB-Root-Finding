function s = same_sign(x, y)
%SAME_SIGN True when x and y are both negative or both positive.
%   Zero and NaN have no usable sign, so the result is false for them.
s = (x < 0 && y < 0) || (x > 0 && y > 0);
end
