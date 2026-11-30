% Reproduce Figures 3.1 and 3.2: admissible tolerances and contraction factors

colors = [0.21 0 0.85; 0.93 0.57 0.13; 1 0.33 0.64; ...
          0 0.55 0.50; 0.56 0.38 0.19; 0 0 0];

% Maximal admissible inner tolerance
gammas = [0.01, 0.05:0.05:0.80, 0.81:0.01:0.98, ...
          0.985, 0.99, 0.995, 0.9975, 0.999, 0.9995, 1.00];
eps_max = zeros(size(gammas));
for j = 1:numel(gammas)
    eps_max(j) = eps_star(gammas(j));
end

figure;
plot(gammas,eps_max,'Color',colors(1,:),'LineWidth',2)
xlabel('$\gamma_B$','Interpreter','latex')
ylabel('$\varepsilon_{\max}$','Interpreter','latex')
xlim([0 1.05])
ylim([0 0.32])
grid on

% Guaranteed factors, with the explicit bound rho_B + 3*epsilon dashed
gamma_B_vals = [0.25, 0.5, 0.75, 0.9, 0.98, 1.0];
fig = figure;
layout = tiledlayout(fig,1,2);
ax1 = nexttile(layout);
hold(ax1,'on');
ax2 = nexttile(layout);
hold(ax2,'on');
lines = gobjects(numel(gamma_B_vals),1);
labels = cell(size(gamma_B_vals));

for k = 1:numel(gamma_B_vals)
    gamma_B = gamma_B_vals(k);
    rho_B = sqrt(1-gamma_B^2);
    [eps_max, rho_max] = eps_star(gamma_B);
    U = @(r) gamma_B*r.*sqrt((1-r)./(1+r))-rho_B*(1-r);

    eps_log = logspace(-6,log10(eps_max),121);
    rho_log = zeros(size(eps_log));
    for j = 1:numel(eps_log)
        lo = rho_B;
        hi = rho_max;
        for it = 1:70
            mid = (lo+hi)/2;
            if U(mid) < eps_log(j), lo = mid; else, hi = mid; end
        end
        rho_log(j) = (lo+hi)/2;
    end
    rho = linspace(rho_B,rho_max,81);
    log_points = [eps_log(:), rho_log(:)];
    extra_points = [U(rho(2:end))', rho(2:end)'];
    data = unique([log_points; extra_points],'rows');

    plot(ax1,data(:,1),data(:,2),'Color',colors(k,:),'LineWidth',2);
    lines(k) = plot(ax2,[0;data(:,1)],[rho_B;data(:,2)], ...
        'Color',colors(k,:),'LineWidth',2);
    labels{k} = sprintf('$\\gamma_B=%g$',gamma_B);

    % The corollary applies only up to (1-rho_B)/4
    simple_max = (1-rho_B)/4;
    epsilon = logspace(-6,log10(simple_max),81);
    plot(ax1,epsilon,rho_B+3*epsilon,'--','Color',colors(k,:),'LineWidth',1);
    epsilon = linspace(0,simple_max,81);
    plot(ax2,epsilon,rho_B+3*epsilon,'--','Color',colors(k,:),'LineWidth',1);
end

set(ax1,'XScale','log','XTick',[1e-6 1e-4 1e-2 1e-1]);
set(ax2,'XTick',[0 0.1 0.2 0.3]);
xlim(ax1,[1e-6 0.32]);
xlim(ax2,[0 0.32]);
title(ax1,'(a) Logarithmic scale');
title(ax2,'(b) Linear scale');
for ax = [ax1 ax2]
    xlabel(ax,'$\varepsilon$','Interpreter','latex');
    ylabel(ax,'Contraction factor');
    ylim(ax,[-0.025 1.035]);
    yticks(ax,0:0.25:1);
    grid(ax,'on');
end
key = legend(ax2,lines,labels,'Interpreter','latex','NumColumns',3, ...
    'Box','off');
key.Layout.Tile = 'south';

function [eps_max, rho_max] = eps_star(gamma_B)
% Maximize U by bisecting its stationary-point equation
rho_B = sqrt(1-gamma_B^2);
lo = rho_B;
hi = 1;
for it = 1:100
    mid = (lo+hi)/2;
    h = gamma_B*(mid^2+mid-1)-rho_B*(1+mid)*sqrt(1-mid^2);
    if h < 0, lo = mid; else, hi = mid; end
end
rho_max = (lo+hi)/2;
% eps_max = U(rho_max)
eps_max = gamma_B*rho_max*sqrt((1-rho_max)/(1+rho_max))-rho_B*(1-rho_max);
end
