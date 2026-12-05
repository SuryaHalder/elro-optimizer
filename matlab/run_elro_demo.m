% Standalone ELRO demonstration script (pure MATLAB, zero toolbox dependencies)
clear; clc;

dim = 10;
cfg.PopulationSize = 25;
cfg.MaxEvaluations = 2000;
cfg.RefineFraction = 0.30;

% Shifted benchmark test suite
rng(101, 'twister'); s_sph = -35 + 70 * rand(1, dim);
rng(104, 'twister'); s_ros = -10.5 + 21 * rand(1, dim);
rng(108, 'twister'); s_ack = -11.2 + 22.4 * rand(1, dim);

tests = {
    'Shifted Sphere',     -100, 100, @(x) sum((x - s_sph).^2);
    'Shifted Rosenbrock', -30,  30,  @(x) sum(100 * ((x(2:end) - s_ros(2:end) + 1) - (x(1:end-1) - s_ros(1:end-1) + 1).^2).^2 + (1 - (x(1:end-1) - s_ros(1:end-1) + 1)).^2);
    'Shifted Ackley',     -32,  32,  @(x) -20 * exp(-0.2 * sqrt(mean((x - s_ack).^2))) - exp(mean(cos(2 * pi * (x - s_ack)))) + 20 + exp(1)
};

for k = 1:size(tests, 1)
    cfg.Lower = tests{k, 2} * ones(1, dim);
    cfg.Upper = tests{k, 3} * ones(1, dim);
    res = elro(tests{k, 4}, cfg, 1);
    fprintf('%-20s | BestFit = %.4e | Evals = %d/%d\n', ...
        tests{k, 1}, res.bestFit, res.evaluations, cfg.MaxEvaluations);
end
