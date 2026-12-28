function [x, threshold] = closing_step(x, xa, ya, xb, xa0, ya0, epsx, threshold)
%CLOSING_STEP Moves a point within EPSX/2 of an end of the bracket inside.
%   The step from that end gets to the other side of the root. At b, it is
%   EPSX/2. X is an end of the bracket if there are no numbers inside.
h = 0.5 * epsx;
dx = xa - xb;
if abs(x - xa) <= h
    % At the retained end a, it is the step of the secant through a and the point dropped
    % beyond it, if that is longer and ends at least EPSX/2 before b. Otherwise only a step
    % that falls on a itself is moved.
    u = abs(xa - xa0) * (abs(ya) / (abs(ya0) - abs(ya)));
    if u > h && u < abs(dx) - h
        h = u;
    elseif x ~= xa
        return;
    end
    if dx < 0
        x = xa + h;
    else
        x = xa - h;
    end
    threshold = min(threshold, epsx); % If a is just flat: bisect
elseif dx < 0
    x = xb - h;
else
    x = xb + h;
end
% If EPSX/2 is lost to rounding: take the next number inside
if x == xa
    x = next_after(xa, xb);
elseif x == xb
    x = next_after(xb, xa);
end
end
