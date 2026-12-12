%RUN_ALL  Runs tests, all demos and the comparison. Output: console log + figures/*.png
%   Usage:  >> run_all        (MATLAB or GNU Octave; ~10 s)
addpath(pwd); set(0, 'defaultfigurevisible', 'off');
test_theory();
demo_vulnerable();
demo_real_decay();
demo_improved();
demo_continuous();
compare_systems();
validate_random_keys();
sim_noise_threshold();
demo_text();
fprintf('\nDone. Figures written to %s\n', fullfile(pwd, 'figures'));
