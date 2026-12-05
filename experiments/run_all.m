function run_all()
%RUN_ALL  Reproduces all figures and tables of the paper.
%   Output: figures/ (pdf files and LaTeX tables), intermediate results: results/.
%   The Monte Carlo error curves in fig_legendre and the timings in fig_runtime take
%   the most time (about an hour or more in total, depending on the machine).
    scripts = {'table_naive_vs_dis', 'table_threshold_search', 'fig_runtime', ...
               'fig_legendre', 'fig_hermite', 'table_sums'};
    for k = 1:numel(scripts)
        fprintf('\n===== %s =====\n', scripts{k});
        run_script(fullfile(fileparts(mfilename('fullpath')), [scripts{k} '.m']));
    end
end

function run_script(file)
% Runs a script in its own workspace (the scripts start with "clear").
    run(file);
end
