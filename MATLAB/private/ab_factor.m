function m = ab_factor(y3, y_moved)
%AB_FACTOR Anderson-Bjorck reduction factor, 0.5 when it is not positive.
m = 1 - y3 / y_moved;
if ~(m > 0)
    m = 0.5;
end
end
