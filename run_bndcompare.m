%Comparing predicted convergence factors when M=A, Figure 5.1

height = 2/3;

set(0,...
'defaultfigureposition',[180 100 800 800*height],...
'defaultaxeslinewidth',1,...
'defaultaxesfontsize',18,...
'defaultlinelinewidth',2,...
'defaultpatchlinewidth',1,...
'defaultlinemarkersize',10,...
'defaulttextinterpreter','latex');

rho = logspace(-3,log10(0.618),1000);
e = rho.*sqrt(1-rho)./sqrt(1+rho);
figure
semilogx(e,rho)
hold on

e = logspace(-3,log10(1/2),1000);
semilogx(e,sin(0.5*asin(2*e)))
legend('Theorem 3.1','phase-two rate $\nu$','Location','northwest', 'Interpreter','latex')
xlabel('$\varepsilon$')
ylabel('Contraction factor')

