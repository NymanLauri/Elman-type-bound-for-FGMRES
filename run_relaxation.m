% Constant and relaxing inner tolerances, Figure 5.1

[A,M,b,factor,gamma,rho_B] = convection_diffusion_problem(1e-3);
epsilon = 0.01;
alpha = [0, 0.15];
maxit = 100;
reltol = 1e-10;
labels = {'Constant tolerance','Relaxing tolerance'};
colors = [0.93 0.57 0.13; 0 0.5 0.5];

fig = figure;
layout = tiledlayout(fig,1,2);
ax1 = nexttile(layout); hold(ax1,'on');
ax2 = nexttile(layout); hold(ax2,'on');
handles = gobjects(1,4);
for p = 1:length(alpha)
    r = fgmres(A,M,b,factor,epsilon,alpha(p),maxit,reltol);
    % Theorem 2.2 with the perturbation recurrence from Lemma 2.3
    q = ones(r.iterations,1);
    valid = r.eta_upper < gamma;
    q(valid) = rho_B*sqrt(1-r.eta_upper(valid).^2)+gamma*r.eta_upper(valid);
    theory_bound = [1;cumprod(q)];
    iters = (0:r.iterations)';

    semilogy(ax1,iters,r.residual,'-','Color',colors(p,:),'LineWidth',1.5);
    semilogy(ax1,iters,theory_bound,'--','Color',colors(p,:),'LineWidth',1.5);
    plot(ax2,1:r.iterations,r.requested_tolerance,'-', ...
        'Color',colors(p,:),'LineWidth',1.5);
    handles(p) = plot(ax1,nan,nan,'s','Color',colors(p,:), ...
        'MarkerFaceColor',colors(p,:));
end
set(ax1,'YScale','log');
ylim(ax1,[1e-12 2]);
ylabel(ax1,'Relative residual and upper bound');
title(ax1,'(a) Residuals and bounds');
ylim(ax2,[0.005 0.28]);
ylabel(ax2,'Inner stopping tolerance');
title(ax2,'(b) Inner tolerances');
for ax = [ax1 ax2]
    xlabel(ax,'Outer iteration m');
    grid(ax,'on');
end
handles(3) = plot(ax1,nan,nan,'k-','LineWidth',1.5);
handles(4) = plot(ax1,nan,nan,'k--','LineWidth',1.5);
key = legend(ax1,handles,[labels,{'Residual','Bound'}], ...
    'NumColumns',2,'Box','off','TextColor','k');
key.Layout.Tile = 'south';
