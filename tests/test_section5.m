function tests = test_section5
    % Check the two-step construction and the finite interpolant.
    % SPDX-License-Identifier: MIT
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    root = fileparts(fileparts(mfilename('fullpath')));
    testCase.TestData.oldPath = path;
    addpath(root, fullfile(root, 'section5'));
    testCase.TestData.orbit = adaptive_orbit(12, 2^-10);
end

function teardownOnce(testCase)
    path(testCase.TestData.oldPath);
end

function testCycleRecurrence(testCase)
    o = testCase.TestData.orbit;
    tau = o.tau(1:end-1);
    verifyEqual(testCase, o.tau(2), 0.0009765436615783526, 'AbsTol', 1e-16);
    verifyTrue(testCase, all(diff(o.tau) < 0));
    verifyEqual(testCase, o.delta(1:2:end), o.h(1:2:end) - tau/3, 'AbsTol', 1e-16);
    verifyEqual(testCase, o.delta(2:2:end), tau);
    verifyEqual(testCase, o.zeta(2:2:end), exp(-tau.^1.5), 'AbsTol', 1e-15);
    verifyEqual(testCase, o.zeta(1:2:end), ones(size(o.tau)));
    verifyEqual(testCase, o.r(end), 1);
    verifyTrue(testCase, all(diff(o.r) < 0));
end

function testStrongWolfeAtEndpoints(testCase)
    o = testCase.TestData.orbit;
    s = diff(o.x);
    f = sum(o.x.^2, 2)/2;
    descent = -sum(o.g(1:end-1,:) .* s, 2);
    verifyTrue(testCase, all(descent > 0));
    verifyTrue(testCase, all(-diff(f) >= descent/4));
    verifyTrue(testCase, all(abs(sum(o.g(2:end,:) .* s, 2)) <= descent/2));
end

function testFiniteInterpolant(testCase)
    assumeTrue(testCase, license('test', 'Statistics_Toolbox') && ~isempty(which('KDTreeSearcher')));
    o = testCase.TestData.orbit;
    obj = AdaptiveDFP.finite(o, 0.40);
    verifyGreaterThan(testCase, obj.band(1), 0);
    for k = 1:size(o.x, 1)
        x = o.x(k,:)';
        [f, g] = AdaptiveDFP.valueGrad(obj, x);
        verifyEqual(testCase, f, (x'*x)/2, 'AbsTol', 1e-14);
        verifyEqual(testCase, g, o.g(k,:)', 'AbsTol', 1e-14);
    end

    % Check the cutoff derivative in the transition region around x_1.
    x = o.x(2,:)' + 0.69*obj.radii(2)*[0.6; 0.8];
    [~, g] = AdaptiveDFP.valueGrad(obj, x);
    h = 1e-4*obj.radii(2);
    for e = eye(2)
        df = (AdaptiveDFP.valueGrad(obj, x+h*e) - AdaptiveDFP.valueGrad(obj, x-h*e))/(2*h);
        verifyEqual(testCase, df, g'*e, 'AbsTol', 1e-7);
    end
end
