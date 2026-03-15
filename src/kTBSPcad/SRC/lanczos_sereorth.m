% lancso.m
% Lanczos with selective reorthogonalization
% clear all

% matrix

% G = numgrid('L',118);
% A = delsq(G);
% n = length(A);

function [ev, nconv] = lanczos_sereorth(A, nev, evmin, evmax, maxiter)

%load H00;
%load H01;
%A = H00 + H01 + H01';
%clear H00;
%clear H01;

n = length(A);

% number of eigenvalues sought
%nev = 10;
%evmin = 1.0;
%evmax = 2.0;

% requested accuracy of eigenvalues
tolconv = eps;

% maximum size of basis, max number of matrix vector multiplies
%jmax = 2000;
jmax = maxiter;
% starting vector
z = randn(n,1); startvec = z/norm(z);
vstart = startvec;

cpustart=cputime;
wjm1=[0 0];
wj=[0 eps eps];
wjp1=[];
wjps=[];
flagreort=0;
nconv=0;
r=vstart;
v=[];
alpha=[];
beta=[];
beta(1)=norm(r);

for j=1:jmax
    
    % Basic recursion
    v(:,j)=r/beta(j);
    r = A*v(:,j);
    
    if j > 1 
        r=r-v(:,j-1)*beta(j); 
    end
    
    alpha(j)=r'*v(:,j);
    alpha(j)=(alpha(j)+alpha(j)')/2;
    r=r-v(:,j)*alpha(j);
    beta(j+1)=norm(r);
    %alpha
    %beta
    
    %stop
    % Estimate |A|_2 by |T|_1
    if j==1
        anorm=abs(alpha(1)+beta(2));
    else
        anorm=max(anorm,beta(j)+abs(alpha(j))+beta(j+1));
    end
    
    epert=anorm*eps;
    
    % Update recurrence to determine selective reorth
    
    wjp1(1)=0;
    jv=2:j;
    wjp1(jv)=beta(jv).*wj(jv+1)+(alpha(jv-1)-alpha(j))...
        .*wj(jv)+beta(jv-1).*wj(jv-1)-beta(j)*wjm1(jv);
    wjp1(jv)=(wjp1(jv)+sign(wjp1(jv))*epert)/beta(j+1);
    wjp1(j+1)=epert/beta(j+1);
    wjp1(j+2)=eps;
    wjps(j)=max(abs(wjp1));

    % Test if it is time to reorthogonalize

    if max(abs(wjp1)) > sqrt(eps)
        
        flagreort=1;
        vjj1=[v(:,j) r];
        h1=v(:,1:j-1)'*vjj1;
        vjj1=vjj1-v(:,1:j-1)*h1;
        
        if norm(h1)>10*sqrt(eps),
            vjj1=vjj1-v(:,1:j-1)*(v(:,1:j-1)'*vjj1);
        end
        
        r=vjj1(:,2)-vjj1(:,1)*(vjj1(:,1)'*vjj1(:,2));
        v(:,j)=vjj1(:,1);
        wjp1(2:j+1)=eps;
        wj(2:j)=eps;
    
    end
    
    wjm1=wj;
    wj=wjp1;

    % Is it time to test for convergence
    %if flagreort | j==jmax | beta(j+1)<epert
    if mod(j,100) == 0
        
        T = diag(alpha)+diag(beta(2:j),1)+diag(beta(2:j),-1);
        [s d]=eig(T); d=diag(d);
        bndv=abs(beta(j+1)*s(j,:));
        %convd=bndv<tolconv*anorm;
        cond1 = bndv<tolconv*anorm;
        cond2 = evmin<=d;
        cond3 = d<=evmax;
        convd= (cond1.*cond2').*cond3';
        
        nconv=sum(convd);
        fprintf('%4.0f %3.0f %8.2e %8.2e %15.8e %15.8e \n',j, ...
            nconv,cputime-cpustart,wjps(j),alpha(j),beta(j+1));
        flagreort=0;
        
    end
    
    if beta(j+1)<epert | nconv>=nev 
        break; 
    end
    
end

iconv=find(convd);
[lmb ilmb]=sort(d(iconv));
xv=v*s(:,iconv(ilmb));
ev=d((iconv(ilmb)));


t = cputime-cpustart;
fprintf(['%d/%d eigenvalues converged.\n' ...
    '||AV-VD|| = %e\n||V''V-I|| = %e\n' ...
    'CPU time used: %2.2f\n'], nconv, n, ...
    norm(xv'*xv-eye(size(xv,2))), ...
    norm(A*xv-xv*diag(lmb))/anorm, t)

