function z = next_after(x, y)
%NEXT_AFTER The next number after x in the direction of y.
%   Both are finite and x ~= y.
if x == 0
    z = sign(y) * eps(0);
elseif (y > x) == (x > 0)
    z = typecast(typecast(x, 'int64') + int64(1), 'double');
else
    z = typecast(typecast(x, 'int64') - int64(1), 'double');
end
end
