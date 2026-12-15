function results = ModAB_benchmark(min_time)
%MODAB_BENCHMARK Compares modAB_root with fzero on the 101 benchmark problems.
%   ModAB_benchmark prints, for each problem, the number of function
%   evaluations, the residual |f(x)| at the returned root and the time per
%   solve of both solvers, followed by the totals.
%   ModAB_benchmark(MIN_TIME) times each solve for at least MIN_TIME seconds
%   (default 0.02); MIN_TIME = 0 skips the timing.
%   RESULTS = ModAB_benchmark(...) also returns a struct array with the data.
%
%   Both solvers stop at about the same bracket width. modAB_root stops when
%   the width is at most xtol*max(|x|, 1). MATLAB's fzero (Brent-Dekker) stops
%   when half the width is at most 2*TolX*max(|b|, 1), so it gets
%   TolX = xtol/4. Octave's fzero is a different algorithm (Alefeld, Potra and
%   Shi) with an absolute TolX: it stops when the width is at most
%   4*eps*|u| + 2*TolX, u the better endpoint, so it gets
%   TolX = xtol*max(|x|, 1)/2 per problem, x the root modAB_root found.
%
%   A solve fails (marked *) when it returns NaN or raises an error. fzero
%   refuses brackets with a non-finite end value, so f100 (f(0) = -inf) is an
%   fzero failure. On discontinuities and poles (f38-f40, f76-f78, f81) both
%   solvers return the jump; fzero then also gives a negative exit flag
%   (marked !, "possible singularity"), which is reported but not counted as
%   a failure. Evaluation totals are given both over all problems and over
%   the problems that both solvers solved.

if nargin < 1 || isempty(min_time), min_time = 0.02; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'code'));

xtol = 1e-14;
is_octave = exist('OCTAVE_VERSION', 'builtin') ~= 0;
if is_octave
    platform = ['Octave ', OCTAVE_VERSION];
    tolx_str = 'xtol*max(|x|,1)/2';
else
    platform = ['MATLAB ', version];
    tolx_str = 'xtol/4';
end

problems = benchmark_problems();
n = size(problems, 1);
results = struct('name', problems(:, 1), ...
    'modab_x', NaN, 'modab_evals', 0, 'modab_res', NaN, 'modab_time', NaN, 'modab_ok', false, ...
    'fzero_x', NaN, 'fzero_evals', 0, 'fzero_res', NaN, 'fzero_time', NaN, 'fzero_ok', false, ...
    'fzero_flag', NaN);

ws = warning('off', 'all'); % fzero warns on singularities and on Octave's tolerance checks
cleanup = onCleanup(@() warning(ws));

fprintf('modAB_root vs fzero, %s, xtol = %g, fzero TolX = %s\n', platform, xtol, tolx_str);
fprintf('%s\n', repmat('=', 1, 100));
fprintf('%4s | %6s %6s | %10s %10s | %10s %10s | %24s\n', 'Func', 'modAB', 'fzero', ...
    'modAB |f|', 'fzero |f|', 'modAB us', 'fzero us', 'x (modAB)');
fprintf('%s\n', repmat('-', 1, 100));

for i = 1:n
    [name, f, a, b] = problems{i, :};

    % modAB_root
    try
        [x, evals] = modAB_root(f, a, b, 0, xtol, 0);
        results(i).modab_x = x;
        results(i).modab_evals = evals;
        results(i).modab_res = abs(f(x));
        results(i).modab_ok = ~isnan(x);
        results(i).modab_time = time_solve(@() modAB_root(f, a, b, 0, xtol, 0), min_time);
    catch err %#ok<NASGU>
        results(i).modab_ok = false;
    end

    % fzero
    if is_octave
        xm = results(i).modab_x;
        if ~isfinite(xm), xm = 1; end
        opts = optimset('TolX', xtol * max(abs(xm), 1) / 2, 'Display', 'off');
    else
        opts = optimset('TolX', xtol / 4, 'Display', 'off');
    end
    try
        [x, ~, flag, out] = fzero(f, [a, b], opts);
        results(i).fzero_x = x;
        results(i).fzero_evals = out.funcCount;
        results(i).fzero_res = abs(f(x));
        results(i).fzero_flag = flag;
        results(i).fzero_ok = ~isnan(x);
        results(i).fzero_time = time_solve(@() fzero(f, [a, b], opts), min_time);
    catch err %#ok<NASGU>
        results(i).fzero_ok = false;
    end

    r = results(i);
    fprintf('%4s | %6s %6s | %10.3e %10.3e | %10s %10s | %24.17g\n', name, ...
        count_str(r.modab_evals, r.modab_ok, 1), count_str(r.fzero_evals, r.fzero_ok, r.fzero_flag), ...
        r.modab_res, r.fzero_res, time_str(r.modab_time), time_str(r.fzero_time), r.modab_x);
end

ok_m = [results.modab_ok];
ok_f = [results.fzero_ok];
both = ok_m & ok_f;
ev_m = [results.modab_evals];
ev_f = [results.fzero_evals];
t_m = [results.modab_time];
t_f = [results.fzero_time];

fprintf('%s\n', repmat('-', 1, 100));
fprintf('%-38s %10s %10s %8s\n', '', 'modAB', 'fzero', 'ratio');
fprintf('%-38s %10d %10d\n', 'Solved', sum(ok_m), sum(ok_f));
fprintf('%-38s %10d %10d %8.3f\n', 'Evaluations, all problems', sum(ev_m), sum(ev_f), sum(ev_f) / sum(ev_m));
fprintf('%-38s %10d %10d %8.3f\n', sprintf('Evaluations, %d solved by both', sum(both)), ...
    sum(ev_m(both)), sum(ev_f(both)), sum(ev_f(both)) / sum(ev_m(both)));
if min_time > 0
    tm = sum(t_m(both));
    tf = sum(t_f(both));
    fprintf('%-38s %10.1f %10.1f %8.3f\n', sprintf('Time (us), %d solved by both', sum(both)), ...
        1e6 * tm, 1e6 * tf, tf / tm);
end
flagged = {results(ok_f & [results.fzero_flag] < 0).name};
if ~isempty(flagged)
    fprintf('fzero negative exit flag on: %s\n', strjoin(flagged, ', '));
end
failed_f = {results(~ok_f).name};
if ~isempty(failed_f)
    fprintf('fzero failed on: %s\n', strjoin(failed_f, ', '));
end
failed_m = {results(~ok_m).name};
if ~isempty(failed_m)
    fprintf('modAB failed on: %s\n', strjoin(failed_m, ', '));
end
if nargout == 0
    clear results;
end
end

function t = time_solve(solve, min_time)
% Seconds per call: repeats the solve until MIN_TIME has passed, best of 3 rounds.
t = NaN;
if min_time <= 0
    return;
end
reps = 1;
tic;
solve();
t1 = toc;
if t1 > 0
    reps = max(1, ceil(min_time / t1));
end
t = Inf;
for rnd = 1:3
    tic;
    for k = 1:reps
        solve();
    end
    t = min(t, toc / reps);
end
end

function s = count_str(evals, ok, flag)
if ~ok
    s = sprintf('%d*', evals); % * marks a failed solve
elseif flag < 0
    s = sprintf('%d!', evals); % ! marks a negative fzero exit flag
else
    s = sprintf('%d', evals);
end
end

function s = time_str(t)
if isnan(t)
    s = '-';
else
    s = sprintf('%.2f', 1e6 * t);
end
end
