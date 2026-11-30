% Convection-diffusion experiment, Figure 4.1

strengths = [1, 1e-3];
tolerances = [0, 0.01, 0.03];
maxit = 100;
reltol = 1e-10;
colors = [0 0 0; 0.93 0.57 0.13; 0 0.5 0.5];
markers = {'none','o','s'};

fig = figure;
layout = tiledlayout(fig,1,2);
for k = 1:length(strengths)
    s = strengths(k);
    [A,M,b,factor,gamma,rho_B] = convection_diffusion_problem(s);
    U = @(rho) gamma*rho.*sqrt((1-rho)./(1+rho))-rho_B*(1-rho);
    stationary = @(rho) gamma*(rho.^2+rho-1) ...
        -rho_B*(1+rho).*sqrt(1-rho.^2);
    rho_max = fzero(stationary,[rho_B,1]);

    ax = nexttile(layout);
    hold(ax,'on');
    handles = gobjects(1,4);
    for p = 1:length(tolerances)
        epsilon = tolerances(p);
        if epsilon == 0
            rho = rho_B;
        else
            rho = fzero(@(rho) U(rho)-epsilon,[rho_B,rho_max]);
        end
        r = fgmres(A,M,b,factor,epsilon,0,maxit,reltol);
        iters = (0:r.iterations)';
        theory_bound = rho.^iters;

        handles(p) = semilogy(ax,iters,r.residual,'-', ...
            'Color',colors(p,:),'Marker',markers{p},'LineWidth',1.5);
        semilogy(ax,iters,theory_bound,'--', ...
            'Color',colors(p,:),'LineWidth',1.5);
    end
    set(ax,'YScale','log');
    ylim(ax,[1e-14 2]);
    xlabel(ax,'Outer iteration m');
    ylabel(ax,'Relative residual');
    title(ax,sprintf('s = %g',s));
    grid(ax,'on');
end
handles(4) = plot(ax,nan,nan,'k--','LineWidth',1.5);
key = legend(ax,handles,{'Exact reference','\epsilon = 0.01', ...
    '\epsilon = 0.03','Geometric bounds'},'NumColumns',2, ...
    'Box','off','TextColor','k');
key.Layout.Tile = 'south';
