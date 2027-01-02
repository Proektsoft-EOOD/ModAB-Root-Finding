function z = signed_power(y, p, log_scale)
%SIGNED_POWER sign(y)*|y/scale|^p for y ~= 0.
%   The result is never 0, so it keeps its sign.
z = exp(p * (log(abs(y)) - log_scale));
if z == 0
    z = realmin * eps; % The smallest positive number
end
if y < 0
    z = -z;
end
end
