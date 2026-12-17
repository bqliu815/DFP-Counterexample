classdef AdaptiveDFP
% Fixed finite interpolant and fminunc interface, based on the polar solver.
% SPDX-License-Identifier: MIT
methods (Static)
function obj=finite(o,fraction)
    assert(fraction>0 && fraction<0.5);
    obj.points=o.x;obj.corrections=(o.zeta-1).*o.x;
    obj.tree=KDTreeSearcher(obj.points);
    [~,d]=knnsearch(obj.tree,obj.points,'K',2);
    obj.radii=fraction*d(:,2);assert(all(obj.radii>0));
    obj.ratio=max(vecnorm(obj.corrections,2,2)./obj.radii);
    obj.perturbation=(21/2)*obj.ratio;
    obj.band=[1-obj.perturbation,1+obj.perturbation];
    obj.steps=2*o.cycles;obj.cycles=o.cycles;
end
function [f,g]=valueGrad(obj,x)
    f=.5*(x'*x);g=x;
    [i,d]=knnsearch(obj.tree,x');rho=obj.radii(i);
    if d>=rho,return,end
    v=x-obj.points(i,:)';corr=obj.corrections(i,:)';u=d/rho;
    if u<=1/3,phi=1;dp=0;else
        z=(3*u-1)/2;phi=1-10*z^3+15*z^4-6*z^5;
        dp=-45*z^2*(1-z)^2;
    end
    cv=corr'*v;f=f+phi*cv;g=g+phi*corr;
    if d>0 && dp~=0,g=g+cv*dp*v/(rho*d);end
end
function result=solve(obj,o,method,maxIter)
    x0=o.x(1,:)';L=chol(o.h0,'lower');tol=1e-10;
    trace=zeros(maxIter+1,5);nr=0;
    opts=optimset('Algorithm','quasi-newton','HessUpdate',method,'GradObj','on', ...
        'Display','off','TolFun',0,'TolX',0,'MaxIter',maxIter,'MaxFunEvals',100000,'OutputFcn',@observe);
    started=tic;
    [zz,fval,flag,out]=fminunc(@evaluate,[0;0],opts);
    elapsed=toc(started);xx=x0+L*zz;[fv,gg]=AdaptiveDFP.valueGrad(obj,xx);
    assert(abs(fv-fval)<1e-12*max(1,abs(fval)));
    if norm(gg)<=tol
        status='gradient_tolerance';
    elseif out.iterations>=maxIter
        status='iteration_limit';
    else
        status='solver_stopped';
        warning('DFP:EarlyStop','%s stopped early: %s',method,out.message);
    end
    result.trace=array2table(trace(1:nr,:),'VariableNames',{'iteration','function_value','gradient_norm','x1','x2'});
    result.x=xx;result.output=out;
    assert(nr>0 && norm([trace(nr,4);trace(nr,5)]-xx)<1e-10);
    assert(all(diff(trace(1:nr,1))==1));
    assert(all(isfinite(trace(1:nr,:)),'all'));
    result.summary=struct('method',method,'cycles',o.cycles,'prefix_steps',2*o.cycles, ...
        'status',status,'exitflag',flag,'iterations',out.iterations,'function_evaluations',out.funcCount, ...
        'minimum_gradient_norm',min(trace(1:nr,3)), 'final_gradient_norm',norm(gg),'elapsed_seconds',elapsed,'hessian_band',obj.band, ...
        'max_iterations',maxIter,'gradient_tolerance',tol,'matlab_version',version,'solver_message',out.message);
    function [f,gz]=evaluate(zz)
        [f,gx]=AdaptiveDFP.valueGrad(obj,x0+L*zz);gz=L'*gx;
    end
    function stop=observe(zz,values,state)
        xx=x0+L*zz;[ff,gg]=AdaptiveDFP.valueGrad(obj,xx);
        stop=norm(gg)<=tol||values.iteration>=maxIter;
        if strcmp(state,'iter')||strcmp(state,'init')
            if nr==0||trace(nr,1)~=values.iteration,nr=nr+1;end
            trace(nr,:)=[values.iteration,ff,norm(gg),xx'];
        end
    end
end
function writeJSON(path,s)
    fid=fopen(path,'w');assert(fid>0);cleanup=onCleanup(@()fclose(fid));fprintf(fid,'%s\n',jsonencode(s,'PrettyPrint',true));
end
end
end
