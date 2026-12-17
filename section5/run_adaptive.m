function run_adaptive(outdir,stage)
%RUN_ADAPTIVE Generate the Section 5 data from the recurrence in Section 2.
% SPDX-License-Identifier: MIT
%   run_adaptive('results') or run_adaptive('results','geometry') etc.
%   Each full run uses a new output directory or an empty data directory.
if nargin<1, outdir=fullfile(fileparts(mfilename('fullpath')),'results'); end
if nargin<2, stage='all'; end
assert(ismember(string(stage),["geometry","solvers","figures","all","smoke"]));
if ~isfolder(outdir), mkdir(outdir); end
[ok,att]=fileattrib(outdir); assert(ok); outdir=att.Name;
fn=@(name)fullfile(outdir,name);
J=100000; tau0=2^(-10); fraction=0.40;
if strcmp(stage,'smoke')
    small=adaptive_orbit(200,tau0);
    obj=AdaptiveDFP.finite(small,fraction);
    validateObj(obj,small);
    sol=AdaptiveDFP.solve(obj,small,'bfgs',100);
    recurrence=small.summary;
    recurrence.armijo_failures=sum(small.armijo<1/4);
    recurrence.strong_failures=sum(small.strong>1/2);
    AdaptiveDFP.writeJSON(fn('smoke.json'),struct('recurrence',recurrence,'solver',sol.summary));
    return
end
if ismember(string(stage),["geometry","all"])
    files={'setup.json','geometry.mat','dfp.mat','bfgs.mat','matched_finite.mat'};
    assert(~any(isfile(fullfile(outdir,files))), ...
        'Use a fresh directory or select a single stage to reuse saved data.');
    fprintf('MATLAB %s, %s, %d computational thread(s)\n',version,computer,maxNumCompThreads);
    small=adaptive_orbit(5,tau0);
    assert(small.summary.passed==10);
    fprintf('Five-cycle check passed. Generating %d cycles.\n',J);
    tic; geometry=adaptive_orbit(J,tau0); seconds=toc;
    assert(isequal(small.tau,geometry.tau(1:6)));
    disp(geometry.summary);
    obj=AdaptiveDFP.finite(geometry,fraction);
    validateObj(obj,geometry);
    save(fn('geometry.mat'),'geometry','-v7.3');
    AdaptiveDFP.writeJSON(fn('geometry.json'),geometry.summary);
    idx=unique([1,10,100,1000,10000,25000,50000,J])';
    diagtable=table(idx,geometry.tau(idx+1),geometry.increment(idx), ...
        (geometry.tau(idx+1).^(-1.5)-tau0^(-1.5))./idx, ...
        geometry.delta(2*idx-1)./geometry.tau(idx),geometry.delta(2*idx)./geometry.tau(idx), ...
        geometry.r(2*idx+1),geometry.theta(2*idx+1)/(2*pi), ...
        'VariableNames',{'cycles','tau','last_increment','mean_increment','turn_even_over_tau', ...
        'turn_odd_over_tau','radius','revolutions'});
    writetable(diagtable,fn('cycles.csv'));
    fixedData=[obj.points,obj.corrections,obj.radii];
    save(fn('matched_finite.mat'),'fixedData','-v7.3');
    config=struct('cycles',J,'sites',size(fixedData,1),'tau0',tau0, ...
        'x0',geometry.x(1,:),'H0',geometry.h0,'radius_fraction',fraction, ...
        'max_correction_ratio',obj.ratio,'perturbation',obj.perturbation, ...
        'hessian_band',obj.band,'terminal_radius',geometry.r(end),'environment',version, ...
        'architecture',computer,'threads',maxNumCompThreads,'trajectory_seconds',seconds);
    disp(config); AdaptiveDFP.writeJSON(fn('setup.json'),config);
    writeVersions(fn('versions.txt'));
    fprintf('Finite objective passed the numerical Hessian bound.\n');
end
if ismember(string(stage),["solvers","all"])
    if ~exist('geometry','var')
        load(fn('geometry.mat'),'geometry'); load(fn('matched_finite.mat'),'fixedData');
        obj=AdaptiveDFP.finite(geometry,fraction);
        assert(geometry.cycles==J && geometry.tau0==tau0 && isfield(geometry,'normalized'));
        assert(isequal([obj.points,obj.corrections,obj.radii],fixedData));
        validateObj(obj,geometry);
    end
    assert(~isempty(which('fminunc')),'Optimization Toolbox required for the solver runs.');
    for method={'bfgs','dfp'}
        name=method{1}; sol=AdaptiveDFP.solve(obj,geometry,name,5000);
        assert(isequal([sol.trace.x1(1),sol.trace.x2(1)],geometry.x(1,:)));
        record=struct(name,sol); save(fn([name '.mat']),'-struct','record');
        writetable(sol.trace,fn([name '.csv']));
        AdaptiveDFP.writeJSON(fn([name '.json']),sol.summary);
        fprintf('%s: %s, %d steps, %d evaluations, final norm %.13g\n',name, ...
            sol.summary.status,sol.summary.iterations,sol.summary.function_evaluations, ...
            sol.summary.final_gradient_norm);
    end
end
if ismember(string(stage),["figures","all"]), adaptive_figures(outdir); end
fprintf('Completed %s.\n',stage);
end

function validateObj(obj,o)
assert(all(isfinite(obj.points),'all') && obj.perturbation<1);
idx=unique([1:min(10,size(o.x,1)) round(linspace(1,size(o.x,1),64))]);
for k=idx
    [f,g]=AdaptiveDFP.valueGrad(obj,o.x(k,:)');
    assert(abs(f-o.r(k)^2/2)<2e-15 && norm(g-o.g(k,:)')<2e-15);
end
% Test the derivative on both sides of a transition annulus.
indices=[2,100,1000,100000,200000];
for k=indices(indices<=size(o.x,1))
    d=[0.6;0.8]; p=o.x(k,:)'+0.69*obj.radii(k)*d;
    e=obj.radii(k)*1e-4;
    [~,grad]=AdaptiveDFP.valueGrad(obj,p);
    fd=(AdaptiveDFP.valueGrad(obj,p+e*d)-AdaptiveDFP.valueGrad(obj,p-e*d))/(2*e);
    assert(abs(fd-d'*grad)<1e-6);
end
end
function writeVersions(path)
f=fopen(path,'w'); assert(f>=0); c=onCleanup(@()fclose(f));
fprintf(f,'%s\n%s\nThreads %d\n',version,computer,maxNumCompThreads);
for name={'optim','stats'}
    v=ver(name{1}); if ~isempty(v),fprintf(f,'%s %s\n',v.Name,v.Version);end
end
end
