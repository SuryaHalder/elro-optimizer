function result = elro(objective, cfg, seed, initial)
%ELRO Elastic Latch–Recoil Optimization (Domain-Agnostic Standalone Implementation)
% Copyright (c) 2026 Surya Halder. All Rights Reserved. Prior written permission required for use.
%
% Syntax:
%   result = elro(objective, cfg)
%   result = elro(objective, cfg, seed)
%   result = elro(objective, cfg, seed, initial)
%
% Inputs:
%   objective : function handle cost = objective(x) where x is a 1xD vector
%   cfg       : struct with fields:
%                 Lower          (1xD lower bounds)
%                 Upper          (1xD upper bounds)
%                 PopulationSize (default 25)
%                 MaxEvaluations (default 2000)
%                 RefineFraction (default 0.30; Phase-3 Hooke-Jeeves budget share)
%                 SymmetryCoupling (default false; optional for symmetric domains)
%   seed      : RNG seed (default 1)
%   initial   : optional N x D matrix of initial candidate positions

    if nargin < 3 || isempty(seed), seed = 1; end
    if nargin < 4, initial = []; end
    rng(seed, 'twister');

    dim = numel(cfg.Lower);
    lb = reshape(cfg.Lower, 1, dim);
    ub = reshape(cfg.Upper, 1, dim);
    span = ub - lb;

    if isfield(cfg, 'PopulationSize'), n = cfg.PopulationSize;
    elseif isfield(cfg, 'Population'), n = cfg.Population;
    else, n = 25;
    end
    if isfield(cfg, 'MaxEvaluations'), maxEval = cfg.MaxEvaluations;
    else, maxEval = 2000;
    end
    if isfield(cfg, 'RefineFraction'), refineFrac = cfg.RefineFraction;
    else, refineFrac = 0.30;
    end
    if isfield(cfg, 'SymmetryCoupling'), symCouple = logical(cfg.SymmetryCoupling);
    else, symCouple = false;
    end

    if isempty(initial)
        positions = lb + rand(n, dim) .* span;
    else
        n = size(initial, 1);
        positions = clamp(initial, lb, ub);
    end

    fitness = inf(n, 1);
    stagnation = zeros(n, 1);
    history = inf(maxEval, 1);
    costs = inf(maxEval, 1);
    candidates = zeros(maxEval, dim);
    evalCount = 0;

    bestFit = inf;
    bestX = positions(1, :);
    stats = struct('strikes', 0, 'escapes', 0, 'resets', 0, 'alarms', 0, 'polish', 0, 'refine', 0);

    % ---------------- Phase 1: Evaluate Initial Colony ----------------
    initCount = min(n, maxEval);
    for i = 1:initCount
        [f, evalCount, bestFit, bestX, history, costs, candidates] = ...
            evalRecord(objective, positions(i, :), evalCount, bestFit, bestX, history, costs, candidates);
        fitness(i) = f;
    end
    if initCount < n
        [~, validIdx] = min(fitness(1:initCount));
        for i = (initCount + 1):n
            positions(i, :) = positions(validIdx, :);
            fitness(i) = fitness(validIdx);
        end
    end

    iter = 0;
    noImproveSteps = 0;
    if refineFrac > 0
        refineBudget = min(max(12, round(refineFrac * maxEval)), max(0, maxEval - evalCount));
    else
        refineBudget = 0;
    end
    mainLimit = maxEval - refineBudget;

    % ---------------- Phase 2: Multi-State Elastic Latch Colony Loop ----------------
    while evalCount < mainLimit
        iter = iter + 1;
        frac = evalCount / maxEval;

        [~, order] = sort(fitness, 'ascend');
        topK = max(2, ceil(0.25 * n));
        eliteIdx = order(1:topK);
        eliteMean = mean(positions(eliteIdx, :), 1);
        eliteStd = std(positions(eliteIdx, :), 0, 1) + 1e-4 * span;

        % Elite-Guided Colony Alarm
        if noImproveSteps >= max(2 * n, 25) && frac < 0.65 && (mainLimit - evalCount) >= ceil(0.3 * n)
            stats.alarms = stats.alarms + 1;
            noImproveSteps = 0;
            worstCount = max(2, ceil(0.30 * n));
            for w = 1:worstCount
                if evalCount >= mainLimit, break; end
                idx = order(n - w + 1);
                if mod(w, 2) == 1
                    cauchyStep = max(min(tan(pi * (rand(1, dim) - 0.5)), 3.0), -3.0);
                    probe = bestX + 0.06 * cauchyStep .* eliteStd;
                else
                    probe = eliteMean + 0.20 * randn(1, dim) .* eliteStd;
                end
                probe = clamp(probe, lb, ub);
                [f, evalCount, bestFit, bestX, history, costs, candidates, improved] = ...
                    evalRecord(objective, probe, evalCount, bestFit, bestX, history, costs, candidates);
                stats.resets = stats.resets + 1;
                if f < fitness(idx)
                    positions(idx, :) = probe;
                    fitness(idx) = f;
                    stagnation(idx) = 0;
                end
                if improved, noImproveSteps = 0; end
            end
            [~, order] = sort(fitness, 'ascend');
        end

        for r = 1:n
            if evalCount >= mainLimit, break; end
            i = order(r);
            xi = positions(i, :);

            pbest = positions(order(randi(topK)), :);
            peers = setdiff(1:n, i);
            if numel(peers) >= 2
                rp = peers(randperm(numel(peers), 2));
                r1 = rp(1); r2 = rp(2);
            else
                r1 = i; r2 = i;
            end

            if (iter == 1 && r > ceil(0.5 * n)) || stagnation(i) >= 3
                % ---- State B: Elastic Rebound ----
                stats.escapes = stats.escapes + 1;
                stagnation(i) = 0;

                if iter <= 2 && mod(stats.escapes, 2) == 1
                    trial = (lb + ub - xi) + 0.02 * span .* randn(1, dim);
                elseif symCouple && mod(stats.escapes, 3) == 0 && dim >= 2 && mod(dim, 2) == 0
                    half = dim / 2;
                    trial = bestX;
                    trial((half + 1):dim) = bestX(1:half) .* (0.80 + 0.40 * rand(1, half));
                    trial = trial + 0.02 * (1 - frac) * span .* randn(1, dim);
                else
                    cauchyStep = max(min(tan(pi * (rand(1, dim) - 0.5)), 3.0), -3.0);
                    trial = bestX + 0.05 * (1 - 0.6 * frac) * cauchyStep .* (eliteStd + 0.02 * span);
                end

            elseif frac > 0.55
                % ---- State C: Tight Damped Contraction ----
                stats.polish = stats.polish + 1;
                radius = (0.030 * (1 - 0.8 * frac)^1.5 + 0.003) * span;
                step = 0.45 * rand(1, dim) .* (bestX - xi) + 0.30 * (pbest - xi);
                trial = bestX + 0.5 * step + radius .* randn(1, dim);

            else
                % ---- State A: Latch Release (DE/current-to-pbest/1) ----
                stats.strikes = stats.strikes + 1;
                F1 = 0.55 + 0.35 * (1 - frac) * rand();
                F2 = 0.35 + 0.25 * rand();
                CR = 0.80 + 0.15 * frac;

                snap = F1 * (bestX - xi) + F2 * (pbest - xi) + ...
                    0.45 * (1 - 0.4 * frac) * (positions(r1, :) - positions(r2, :));
                mutant = xi + snap;

                trial = xi;
                jrand = randi(dim);
                mask = (rand(1, dim) < CR);
                mask(jrand) = true;
                trial(mask) = mutant(mask);
            end

            trial = clamp(trial, lb, ub);
            [f, evalCount, bestFit, bestX, history, costs, candidates, improved] = ...
                evalRecord(objective, trial, evalCount, bestFit, bestX, history, costs, candidates);

            if f < fitness(i)
                stepDir = trial - positions(i, :);
                positions(i, :) = trial;
                fitness(i) = f;
                stagnation(i) = 0;

                if improved && evalCount < mainLimit
                    ext = clamp(trial + 0.65 * stepDir, lb, ub);
                    [fExt, evalCount, bestFit, bestX, history, costs, candidates, impExt] = ...
                        evalRecord(objective, ext, evalCount, bestFit, bestX, history, costs, candidates);
                    stats.strikes = stats.strikes + 1;
                    if fExt < fitness(i)
                        positions(i, :) = ext;
                        fitness(i) = fExt;
                    end
                    improved = improved || impExt;
                end
            else
                stagnation(i) = stagnation(i) + 1;
            end

            if improved
                noImproveSteps = 0;
            else
                noImproveSteps = noImproveSteps + 1;
            end
        end
    end

    % ---------------- Phase 3: Multi-Scale Hooke-Jeeves & Paired Probes ----------------
    if evalCount < maxEval
        stepSize = 0.040 * span;
        if mod(dim, 2) == 0
            half = dim / 2;
            dimOrder = reshape([1:half; (half + 1):dim], 1, []);
        else
            dimOrder = 1:dim;
        end

        sweepCount = 0;
        while evalCount < maxEval
            iter = iter + 1;
            sweepCount = sweepCount + 1;
            baseX = bestX;
            baseFit = bestFit;

            for k = 1:dim
                if evalCount >= maxEval, break; end
                d = dimOrder(k);

                probePlus = bestX;
                probePlus(d) = min(ub(d), bestX(d) + stepSize(d));
                [~, evalCount, bestFit, bestX, history, costs, candidates, imp1] = ...
                    evalRecord(objective, probePlus, evalCount, bestFit, bestX, history, costs, candidates);
                stats.refine = stats.refine + 1;

                if ~imp1 && evalCount < maxEval
                    probeMinus = bestX;
                    probeMinus(d) = max(lb(d), bestX(d) - stepSize(d));
                    [~, evalCount, bestFit, bestX, history, costs, candidates, imp2] = ...
                        evalRecord(objective, probeMinus, evalCount, bestFit, bestX, history, costs, candidates);
                    stats.refine = stats.refine + 1;
                    if imp2
                        stepSize(d) = min(0.15 * span(d), 1.20 * stepSize(d));
                    else
                        stepSize(d) = max(1e-5 * span(d), 0.50 * stepSize(d));
                    end
                elseif imp1
                    stepSize(d) = min(0.15 * span(d), 1.20 * stepSize(d));
                end
            end

            if bestFit < baseFit && evalCount < maxEval
                pat = clamp(bestX + 0.80 * (bestX - baseX), lb, ub);
                [~, evalCount, bestFit, bestX, history, costs, candidates, ~] = ...
                    evalRecord(objective, pat, evalCount, bestFit, bestX, history, costs, candidates);
                stats.refine = stats.refine + 1;
            end

            if mod(dim, 2) == 0 && sweepCount >= 2 && evalCount < maxEval
                half = dim / 2;
                numPairs = min(3, half);
                for p = 1:numPairs
                    if evalCount >= maxEval, break; end
                    if half <= 3, pairIdx = p; else, pairIdx = randi(half); end
                    d1 = pairIdx; d2 = half + pairIdx;
                    pairStep = 0.5 * (stepSize(d1) + stepSize(d2));

                    probe = bestX;
                    probe(d1) = min(ub(d1), bestX(d1) + pairStep);
                    probe(d2) = min(ub(d2), bestX(d2) + pairStep);
                    probe = clamp(probe, lb, ub);
                    [~, evalCount, bestFit, bestX, history, costs, candidates, impP] = ...
                        evalRecord(objective, probe, evalCount, bestFit, bestX, history, costs, candidates);
                    stats.refine = stats.refine + 1;

                    if ~impP && evalCount < maxEval
                        probe2 = bestX;
                        probe2(d1) = max(lb(d1), bestX(d1) - pairStep);
                        probe2(d2) = max(lb(d2), bestX(d2) - pairStep);
                        probe2 = clamp(probe2, lb, ub);
                        [~, evalCount, bestFit, bestX, history, costs, candidates, ~] = ...
                            evalRecord(objective, probe2, evalCount, bestFit, bestX, history, costs, candidates);
                        stats.refine = stats.refine + 1;
                    end
                end
            end
        end
    end

    result = struct('algorithm', 'ELRO', 'bestX', bestX, 'bestFit', bestFit, ...
        'history', history, 'costs', costs, 'candidates', candidates, ...
        'evaluations', evalCount, 'seed', seed, 'iterations', iter, 'states', stats);
end

function x = clamp(x, lb, ub)
    x = min(max(x, lb), ub);
end

function [f, evalCount, bestFit, bestX, history, costs, candidates, improved] = ...
    evalRecord(objective, x, evalCount, bestFit, bestX, history, costs, candidates)
    f = objective(x);
    if ~isfinite(f), f = 1e20; end
    evalCount = evalCount + 1;
    costs(evalCount) = f;
    candidates(evalCount, :) = x;
    improved = false;
    if f < bestFit
        bestFit = f;
        bestX = x;
        improved = true;
    end
    history(evalCount) = bestFit;
end
