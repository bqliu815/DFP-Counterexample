function o = adaptive_orbit(J,tau0)
%ADAPTIVE_ORBIT Two DFP steps per cycle, Section 2 of the MP manuscript.
% k=0,...,2J-1 is stored in rows k+1. The angle and the scale are endogenous.
% x and g are reconstructed only after all radius ratios have been generated.
validateattributes(J,{'double'},{'scalar','integer','positive'});
validateattributes(tau0,{'double'},{'scalar','positive','finite'});
gamma=9/4; n=2*J;
X=[gamma 3/2;3/2 2];   % S_tau Z0 S_tau
o.h0=[(8/9)*tau0^2,-(2/3)*tau0;-(2/3)*tau0,1];
o.cycles=J; o.tau0=tau0;
o.tau=zeros(J+1,1); o.tau(1)=tau0;
o.zeta=ones(n+1,1); o.delta=zeros(n,1); o.logW=zeros(n,1);
o.h=zeros(n,1); o.alpha=zeros(n,1); o.armijo=zeros(n,1); o.strong=zeros(n,1);
o.secant=zeros(n,1); o.update=zeros(n,1); o.normalized=zeros(n+1,3);
o.scaledMinEig=zeros(n,1); o.pTq=zeros(n,1);
I=eye(2);
for j=1:J
    tau=o.tau(j); S=diag([tau,1]);
    % Odd-node gradient change. Avoid subtraction of two numbers near one.
    dz=expm1(-tau*sqrt(tau)); o.zeta(2*j)=1+dz;
    for i=1:2
        k=2*j-2+i;
        o.normalized(k,:)=[X(1,1),X(1,2),X(2,2)];
        hb=X(2,2)/X(1,2); h=tau*hb;
        if i==1
            delta=h-tau/3; change=dz;
        else
            delta=tau; change=-dz;
        end
        assert(delta>0 && delta<pi && X(1,2)>0 && X(1,1)>0 && det(X)>0);
        sn=sin(delta); cs=cos(delta); z=o.zeta(k); zp=o.zeta(k+1);
        dr=h*sn-2*sin(delta/2)^2; r=1+dr;
        assert(dr>0);
        % Same coordinate scale before and after the current DFP step.
        p=[-hb;1]; q=[tau*change*cs/sn-z*tau*h;zp];
        pq=p'*q; assert(pq>0);
        P=I-q*p'/pq; T=[cs,tau*sn;-sn/tau,cs];
        Y=P*X*P'+q*q'/pq; Y=(Y+Y')/2;
        W=T*Y*T'; W=(W+W')/2;
        assert(W(1,2)>0 && W(1,1)>0 && det(W)>0);
        % Check (1) and the secant condition in the unscaled, pre-turn basis.
        v=[-h;1]; w=[q(1)/tau;zp]; H=S*(X\S); Hnew=S*(Y\S);
        Hy=H*w; Hdfp=H-(Hy*Hy')/(w'*Hy)+(v*v')/(v'*w);
        o.secant(k)=norm(Hnew*w-v)/norm(v);
        o.update(k)=norm(Hdfp-Hnew,'fro')/norm(Hnew,'fro');
        o.scaledMinEig(k)=min(eig(W)); o.pTq(k)=pq;
        o.delta(k)=delta; o.h(k)=h; o.logW(k)=log1p(dr);
        o.alpha(k)=det(X)*sn/(tau*X(1,2)*z*r);
        o.armijo(k)=dr*(2+dr)/(2*z*r*h*sn);
        o.strong(k)=zp*abs(cs-sn/h)/(z*r);
        X=W;
    end
    % W11=tau^2*(Z_{2j})11. Formula (12), no fitted or scheduled scales.
    a=sqrt(gamma/X(1,1)); assert(a<1 && a>0);
    o.tau(j+1)=tau*a;
    D=diag([a,1]); X=D*X*D;
end
o.normalized(end,:)=[X(1,1),X(1,2),X(2,2)];
o.r=exp([flipud(cumsum(flipud(o.logW)));0]); o.theta=[0;cumsum(o.delta)];
o.x=o.r.*[cos(o.theta),sin(o.theta)]; o.g=o.zeta.*o.x;
o.increment=diff(o.tau.^(-1.5));
% Independent checks using the actual rounded endpoint data.
s=diff(o.x); f=sum(o.x.^2,2)/2; descent=-sum(o.g(1:end-1,:).*s,2);
assert(all(descent>0) && all(o.alpha>0) && all(o.scaledMinEig>0));
A=-diff(f)./descent; C=abs(sum(o.g(2:end,:).*s,2))./descent;
assert(all(A>=1/4 & C<=1/2) && all(o.armijo>=1/4 & o.strong<=1/2));
assert(max(o.update)<1e-11 && max(o.secant)<1e-11);
assert(abs(o.delta(1)/tau0-1)<1e-14 && o.delta(2)==tau0);
assert(max(abs(o.normalized(1:2:end,1)-gamma))<1e-12);
o.summary=struct('cycles',J,'steps',n,'tau0',tau0,'tau1',o.tau(2),'tau_end',o.tau(end), ...
    'inc_first',o.increment(1),'inc_last',o.increment(end),'inc_average',mean(o.increment), ...
    'inc_min',min(o.increment),'inc_max',max(o.increment), ...
    'delta_even_last_over_tau',o.delta(end-1)/o.tau(end-1),'delta_odd_last_over_tau',o.delta(end)/o.tau(end-1), ...
    'turns',o.theta(end)/(2*pi),'initial_radius',o.r(1),'terminal_radius',o.r(end), ...
    'alpha_even_last',o.alpha(end-1),'alpha_odd_last',o.alpha(end), ...
    'H0_condition',cond(o.h0),'min_armijo',min(o.armijo),'max_strong',max(o.strong), ...
    'endpoint_min_armijo',min(A),'endpoint_max_strong',max(C), ...
    'max_ratio_discrepancy',max([abs(A-o.armijo);abs(C-o.strong)]), ...
    'passed',sum(A>=1/4 & C<=1/2),'eta1',1/4,'eta2',1/2, ...
    'min_scaled_eigenvalue',min(o.scaledMinEig),'min_pTq',min(o.pTq), ...
    'max_secant_residual',max(o.secant),'max_update_residual',max(o.update));
end
