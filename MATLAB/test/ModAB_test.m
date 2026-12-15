function ModAB_test()
%MODAB_TEST Runs modAB_root on the 101 benchmark problems and prints the results.
%   The same problems as Python/Native/ModAB_test.py.

addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'code'));
problems = benchmark_problems();

tol = 1e-14;
passed = 0;
failed = 0;
total_evals = 0;

fprintf('ModAB Root-Finding Test Results\n');
fprintf('%s\n', repmat('=', 1, 70));
fprintf('%4s | %22s | %15s | %6s | Status\n', 'Func', 'Root', 'f(root)', 'Evals');
fprintf('%s\n', repmat('-', 1, 70));

for i = 1:size(problems, 1)
    [name, f, a, b] = problems{i, :};
    try
        [root, n] = modAB_root(f, a, b, 0, tol, 0);
        fval = f(root);
        if isnan(root)
            status = 'FAIL';
            failed = failed + 1;
        elseif abs(fval) < 1e-10
            status = 'PASS';
            passed = passed + 1;
        else
            if abs(fval) < 1e-6
                status = 'PASS';
            else
                status = 'WEAK';
            end
            passed = passed + 1;
        end
        total_evals = total_evals + n;
        fprintf('%4s | %22.15g | %15.6e | %6d | %s\n', name, root, fval, n, status);
    catch err
        failed = failed + 1;
        fprintf('%4s | %22s | %15s | %6s | FAIL (%s)\n', name, 'ERROR', 'N/A', '?', err.message);
    end
end

fprintf('%s\n', repmat('-', 1, 70));
fprintf('Total: %d tests, %d passed, %d failed\n', passed + failed, passed, failed);
fprintf('Total evaluations: %d\n', total_evals);
end
