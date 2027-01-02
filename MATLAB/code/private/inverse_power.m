function z = inverse_power(y, p, log_scale)
%INVERSE_POWER The opposite of signed_power, with P = 1/power.
z = exp(p * log(abs(y)) + log_scale);
if z == 0
    z = realmin * eps; % The smallest positive number
end
if y < 0
    z = -z;
end
end
