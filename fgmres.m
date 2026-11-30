function result = fgmres(A, M, b, factor, tolerance, alpha, maxit, reltol)
% FGMRES with inexact applications of the reference preconditioner M.
% The inner solves use CG. 
% The inner tolerance is tolerance/(relative outer residual)^alpha.

N = length(b);
nrmb = norm(b);

% FGMRES initialization
V = zeros(N,maxit+1);
Z = zeros(N,maxit);
H = zeros(maxit+1,maxit);
V(:,1) = b/nrmb;
res_fgmres = zeros(maxit+1,1);
res_fgmres(1) = 1;
inner_res = zeros(maxit,1);
inner_iterations = zeros(maxit,1);
requested_tolerance = zeros(maxit,1);
mu = zeros(maxit,1);
eta_upper = zeros(maxit,1);

% FGMRES loop
for j = 1:maxit
    rhs = V(:,j);
    tol = tolerance/res_fgmres(j)^alpha;
    requested_tolerance(j) = tol;
    if tol == 0
        z = factor\rhs;
    else
        [z,flag,~,inner_iterations(j)] = pcg(M,rhs,tol,N);
        assert(flag == 0,'CG did not reach the requested tolerance.');
    end

    % Measured preconditioning error and its recurrence bound
    inner_res(j) = norm(M*z-rhs);
    if j == 1
        eta_upper(j) = inner_res(j);
    else
        ratio = min(1,res_fgmres(j)/res_fgmres(j-1));
        eta_upper(j) = ratio*eta_upper(j-1) ...
            + inner_res(j)*sqrt(max(0,1-ratio^2));
    end

    Z(:,j) = z;
    w = A*z;
    mu(j) = norm(rhs-w);

    for pass = 1:2
        for i = 1:j
            h = V(:,i)'*w;
            H(i,j) = H(i,j)+h;
            w = w-V(:,i)*h;
        end
    end
    H(j+1,j) = norm(w);

    y = H(1:j+1,1:j)\(nrmb*eye(j+1,1));
    x = Z(:,1:j)*y;
    r = b-A*x;
    res_fgmres(j+1) = norm(r)/nrmb;

    V(:,j+1) = w/H(j+1,j);
    if res_fgmres(j+1) <= reltol
        break
    end
end

result.iterations = j;
result.residual = res_fgmres(1:j+1);
result.epsilon = inner_res(1:j);
result.inner_iterations = inner_iterations(1:j);
result.requested_tolerance = requested_tolerance(1:j);
result.mu = mu(1:j);
result.eta_upper = eta_upper(1:j);
end
