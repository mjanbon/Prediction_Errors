function tests = test_cmi_max_statistic_test
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.TestData.oldPath = path;
addpath(fileparts(fileparts(mfilename('fullpath'))));
end

function teardownOnce(testCase)
path(testCase.TestData.oldPath);
end

function testKnownNull(testCase)
null = cat(3,[1 3; 2 4],[2 1; 3 6],[0 2; 1 5]);
observed = [2.5 4; 5 7];
s = cmi_max_statistic_test(observed,null,0.5,'time');
verifyEqual(testCase,s.maxNull,[3 2 2;4 6 5]);
verifyEqual(testCase,s.pValuesFWER,[0.5 0.25;0.75 0.25]);
verifyEqual(testCase,s.thresholdFWER,[2;5]);
verifyEqual(testCase,s.sigMaskFWER,[true true;false true]);
verifyGreaterThanOrEqual(testCase,s.pValuesFWER,s.pValuesUncorrected);
g = cmi_max_statistic_test(observed,null,0.5,'timeElectrodes');
verifyEqual(testCase,g.maxNull,[4 6 5]);
verifyEqual(testCase,g.pValuesFWER,[1 1;0.75 0.25]);
verifyGreaterThanOrEqual(testCase,g.pValuesFWER,s.pValuesFWER);
end

function testInvalidSamples(testCase)
null = cat(3,[1 NaN;NaN NaN],[2 7;NaN NaN],[3 8;NaN NaN]);
s = cmi_max_statistic_test([4 10;NaN NaN],null,0.5,'time');
verifyEqual(testCase,s.validTests,[true false;false false]);
verifyEqual(testCase,s.pValuesFWER(1,1),0.25);
verifyTrue(testCase,all(isnan(s.pValuesFWER(~s.validTests))));
verifyFalse(testCase,any(s.sigMaskFWER(~s.validTests)));
verifyTrue(testCase,isnan(s.thresholdFWER(2)));
end

function testPrecisionTiesAndFewPermutations(testCase)
% An exact tie must not become significant after storing the null as single.
s = cmi_max_statistic_test(0.7,repmat(single(0.7),1,1,19),0.05,'time');
verifyEqual(testCase,s.pValuesFWER,1);
s = cmi_max_statistic_test(100,zeros(1,1,2),0.05,'time');
verifyEqual(testCase,s.pValuesFWER,1/3);
verifyEqual(testCase,s.thresholdFWER,Inf);
verifyFalse(testCase,s.sigMaskFWER);
end

function testSingleElectrodeJointScope(testCase)
null = reshape(1:12,1,3,4);
a = cmi_max_statistic_test([5 10 20],null,0.25,'time');
b = cmi_max_statistic_test([5 10 20],null,0.25,'timeElectrodes');
verifyEqual(testCase,a.pValuesFWER,b.pValuesFWER);
verifyEqual(testCase,a.sigMaskFWER,b.sigMaskFWER);
end

function testCriticalValueMatchesPValues(testCase)
for nPerm = [2 19 20 99 500 1000]
    null = repmat(reshape(1:nPerm,1,1,[]),1,4,1);
    observed = [0 nPerm*0.9 nPerm nPerm+1];
    for alpha = [0.01 0.05 0.1]
        s = cmi_max_statistic_test(observed,null,alpha,'time');
        verifyEqual(testCase,s.sigMaskFWER,observed > s.thresholdFWER);
    end
end
end
