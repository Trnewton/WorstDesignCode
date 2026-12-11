%% fig_gda_failure.m
% Three-mode heat example without a saddle point (Fig. 1).
%
%   GDA_fail_cost.png    value functions V(phi_n,theta) and W(theta)
%   GDA_fail_design.png  actuator location under gradient descent-ascent
%   GDA_fail_IC.png      modal energy of the initial condition under
%                        gradient descent-ascent
%
% The problem is a finite-horizon LQR problem in modal coordinates, so all
% value functions are evaluated from the differential Riccati equation.

clear;
close all;

L = 1;
nu = 0.05;
gamma = 0;
sigma = 0.04*L;
R = 1e-3;
T = 5;
Ns = 3;

k = (1:Ns)'*pi/L;
A = -diag(nu*k.^2 + gamma);
Q = eye(Ns);
filter = sqrt(2/L)*exp(-0.5*(sigma*k).^2);

thetaGrid = linspace(0.05*L,0.95*L,401);
nTheta = numel(thetaGrid);
P = zeros(Ns,Ns,nTheta);
W = zeros(nTheta,1);

opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
n2 = Ns^2;

%% Worst-case objective

for j = 1:nTheta
    B = filter.*sin(k*thetaGrid(j));

    rhs = @(s,p) reshape( ...
        A'*reshape(p,Ns,Ns) + reshape(p,Ns,Ns)*A ...
        - reshape(p,Ns,Ns)*(B*B')*reshape(p,Ns,Ns)/R + Q,n2,1);

    [~,p] = ode15s(rhs,[0,T],zeros(n2,1),opts);

    Pj = reshape(p(end,:),Ns,Ns);
    Pj = 0.5*(Pj + Pj');
    P(:,:,j) = Pj;

    W(j) = max(eig(Pj));
end

[minmax,iThetaStar] = min(W);
thetaStar = thetaGrid(iThetaStar);

%% Modal value functions

modeValues = zeros(Ns,nTheta);

for n = 1:Ns
    modeValues(n,:) = squeeze(P(n,n,:));
end

phi2Branch = modeValues(2,:);
[phi2BestResponse,iPhi2BestResponse] = min(phi2Branch);
thetaPhi2BestResponse = thetaGrid(iPhi2BestResponse);

fprintf("worst-case optimal design theta    : %.6f\n",thetaStar)
fprintf("W at the worst-case optimal design : %.8f\n",minmax)
fprintf("V(phi_2,.) at that design          : %.8f\n",phi2Branch(iThetaStar))
fprintf("minimizers of V(phi_2,.)           : %.6f and %.6f\n", ...
    thetaPhi2BestResponse,L-thetaPhi2BestResponse)
fprintf("minimum of V(phi_2,.)              : %.8f\n",phi2BestResponse)

%% Gradient descent-ascent

nIter = 400;
alphaTheta = 1e-1;
alphaZ = 1e-1;

theta = 0.25*L;
z = zeros(Ns,1);
z(1) = 1;

thetaHist = zeros(nIter,1);
zHist = zeros(Ns,nIter);

for it = 1:nIter
    B = filter.*sin(k*theta);
    dB = filter.*k.*cos(k*theta);

    M = B*B'/R;
    dM = (dB*B' + B*dB')/R;

    % Riccati equation and its sensitivity with respect to theta
    rhs = @(s,y) [
        reshape( ...
            A'*reshape(y(1:n2),Ns,Ns) ...
            + reshape(y(1:n2),Ns,Ns)*A ...
            - reshape(y(1:n2),Ns,Ns)*M*reshape(y(1:n2),Ns,Ns) ...
            + Q,n2,1);
        reshape( ...
            A'*reshape(y(n2+1:end),Ns,Ns) ...
            + reshape(y(n2+1:end),Ns,Ns)*A ...
            - reshape(y(n2+1:end),Ns,Ns)*M*reshape(y(1:n2),Ns,Ns) ...
            - reshape(y(1:n2),Ns,Ns)*M*reshape(y(n2+1:end),Ns,Ns) ...
            - reshape(y(1:n2),Ns,Ns)*dM*reshape(y(1:n2),Ns,Ns),n2,1)
    ];

    [~,y] = ode15s(rhs,[0,T],zeros(2*n2,1),opts);

    Pk = reshape(y(end,1:n2),Ns,Ns);
    dPk = reshape(y(end,n2+1:end),Ns,Ns);

    Pk = 0.5*(Pk + Pk');
    dPk = 0.5*(dPk + dPk');

    value = z'*Pk*z;
    gTheta = z'*dPk*z;
    gZ = 2*(Pk*z - value*z);

    thetaHist(it) = theta;
    zHist(:,it) = z;

    theta = theta - alphaTheta*gTheta;
    theta = min(max(theta,thetaGrid(1)),thetaGrid(end));

    z = z + alphaZ*gZ;
    z = z/norm(z);
end

%% Plots

saveDir = fullfile(project_root(),"figs");

if ~exist(saveDir,'dir')
    mkdir(saveDir)
end

fontSize = 20;
figPos = [100 100 900 750];

colors = lines(Ns);

%% (a) Modal value functions and worst-case envelope

f1 = figure('Position',figPos);
hold on

for n = 1:Ns
    plot(thetaGrid,modeValues(n,:), ...
        'Color',colors(n,:), ...
        'LineWidth',1.4, ...
        'DisplayName',sprintf('$V(\\phi_%d,\\theta)$',n));
end

plot(thetaGrid,W,'k','LineWidth',2.5, ...
    'DisplayName','$W(\theta)$');

xline(thetaStar,'k--','LineWidth',1.3, ...
    'DisplayName','$\theta^\circ$');

xline(thetaPhi2BestResponse,'k:','LineWidth',1.5, ...
    'DisplayName','$\theta_{\phi_2}$');
xline(1-thetaPhi2BestResponse,'k:','LineWidth',1.5, ...
    'HandleVisibility','off');

xlabel('\theta')
ylabel('Cost')

legend('Interpreter','latex', ...
    'Location','north','NumColumns',2, ...
    'FontSize',fontSize)

set(gca,'FontSize',fontSize)
set(gca,'LooseInset',max(get(gca,'TightInset'),0.02))
grid on
box on

exportgraphics(f1,fullfile(saveDir,"GDA_fail_cost.png"), ...
    'Resolution',300)

%% (b) GDA actuator iterate

f2 = figure('Position',figPos);

scatter(1:nIter,thetaHist,12,'filled', ...
    'DisplayName','$\theta_k$')
hold on

yline(thetaStar,'k--','LineWidth',1.3, ...
    'DisplayName','$\theta^\circ$');

xlabel('Iteration')
ylabel('\theta_k')

legend('Interpreter','latex', ...
    'Location','best','FontSize',fontSize)

ylim([0,1])

set(gca,'FontSize',fontSize)
set(gca,'LooseInset',max(get(gca,'TightInset'),0.02))
grid on
box on

exportgraphics(f2,fullfile(saveDir,"GDA_fail_design.png"), ...
    'Resolution',300)

%% (c) GDA initial-condition modal energy

f3 = figure('Position',figPos);
hold on

for n = 1:Ns
    scatter(1:nIter,zHist(n,:).^2,20,'+', ...
    'MarkerEdgeColor',colors(n,:), ...
    'DisplayName',sprintf('$\\phi_%d$',n));
end

xlabel('Iteration')
ylabel('Modal energy')

legend('Interpreter','latex', ...
    'Location','east','NumColumns',1, ...
    'FontSize',fontSize)

ylim([0 1])

set(gca,'FontSize',fontSize)
set(gca,'LooseInset',max(get(gca,'TightInset'),0.02))
grid on
box on

exportgraphics(f3,fullfile(saveDir,"GDA_fail_IC.png"), ...
    'Resolution',300)

fprintf("Saved GDA_fail_cost.png, GDA_fail_design.png and GDA_fail_IC.png to %s\n",saveDir)
