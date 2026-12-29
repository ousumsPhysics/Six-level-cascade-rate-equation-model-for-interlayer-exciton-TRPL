%% Six-level cascade rate-equation fit of interlayer-exciton TRPL traces
% Fits four normalized TRPL traces (levels N5-N2) with the six-level model of
% Chapter 6 (Section 6.5) of the thesis. Decay from level i is split equally
% into all lower levels, so only the five total decay rates
% Gamma6...Gamma2 (ns^-1) are free parameters.
%
% Requires: MATLAB with the Optimization Toolbox (lsqnonlin).
% Data:     trpl_dataset.mat (variable "dataset", 5 x N):
%           row 1 = time (ns); rows 2-5 = normalized TRPL of N5, N4, N3, N2.

clear;
load("trpl_dataset.mat");

t_exp   = dataset(1,:).';          % time (ns), column vector
eps0    = 1e-6;                    % floor to avoid zeros
data.N5 = max(dataset(2,:).', eps0);
data.N4 = max(dataset(3,:).', eps0);
data.N3 = max(dataset(4,:).', eps0);
data.N2 = max(dataset(5,:).', eps0);

%% Fit settings
% Parameters (ns^-1): [Gamma6 Gamma5 Gamma4 Gamma3 Gamma2]
p0 = [0.2 0.15 0.23 0.11 0.09];
lb = 1e-3*ones(1,5);
ub = 5*ones(1,5);

opts = optimoptions('lsqnonlin', ...
    'Display','iter', ...
    'MaxIterations',50, ...
    'MaxFunctionEvaluations',2e4, ...
    'FunctionTolerance',1e-8, ...
    'StepTolerance',1e-14);

%% Fit
p_fit = lsqnonlin(@(p) trpl_residuals_ns(p,t_exp,data), p0, lb, ub, opts);

disp('==== Fitted total decay rates Gamma6...Gamma2 (ns^-1) ====')
disp(p_fit)
disp('==== Corresponding lifetimes 1/Gamma (ns) ====')
disp(1 ./ p_fit)

%% Simulate with fitted rates
[t_sim, N] = trpl_model_ns(p_fit, t_exp);
N5m = N(:,5)/max(N(:,5));
N4m = N(:,4)/max(N(:,4));
N3m = N(:,3)/max(N(:,3));
N2m = N(:,2)/max(N(:,2));

%% Plot
figure; hold on
plot(t_exp,data.N5,'k*','MarkerSize',3)
plot(t_exp,data.N4,'r*','MarkerSize',3)
plot(t_exp,data.N3,'b*','MarkerSize',3)
plot(t_exp,data.N2,'g*','MarkerSize',3)
plot(t_sim,N5m,'k-','LineWidth',1)
plot(t_sim,N4m,'r-','LineWidth',1)
plot(t_sim,N3m,'b-','LineWidth',1)
plot(t_sim,N2m,'g-','LineWidth',1)
xlabel('Time (ns)')
ylabel('Normalized population')
legend('N5','N4','N3','N2','Location','northeast')
xlim([0 40])
hold off
theme light

%% ===================== Local functions =====================
function r = trpl_residuals_ns(p, t, data)
% Residuals between peak-normalized model and data for N5-N2.
    [~, N] = trpl_model_ns(p, t(:));
    r = [ N(:,5)/max(N(:,5)) - data.N5
          N(:,4)/max(N(:,4)) - data.N4
          N(:,3)/max(N(:,3)) - data.N3
          N(:,2)/max(N(:,2)) - data.N2 ];
    r = real(r);
end

function [t, N] = trpl_model_ns(p, t_eval)
% Six-level cascade model (Eqs. 6.6-6.11 of the thesis), time in ns.
    Gamma6 = p(1); Gamma5 = p(2); Gamma4 = p(3); Gamma3 = p(4); Gamma2 = p(5);

    % Equal branching into all lower levels
    g6 = Gamma6/5;  g5 = Gamma5/4;  g4 = Gamma4/3;  g3 = Gamma3/2;  g2 = Gamma2;

    % Gaussian pump R(t) = R_peak*exp(-((t-tc)/w)^2); FWHM = 2*sqrt(ln2)*w ~ 0.17 ns
    R_peak       = 100;   % ns^-1 (amplitude not critical: traces are normalized)
    pulse_center = 0.5;   % ns
    pulse_width  = 0.1;   % ns (w)

    N0 = [1 0 0 0 0 0];   % all population initially in the ground level N1

    opts = odeset('RelTol',1e-8,'AbsTol',1e-12);
    [t_sol, N_sol] = ode15s(@rate_eqs, [min(t_eval) max(t_eval)], N0, opts);
    N = interp1(t_sol, N_sol, t_eval, 'pchip');
    t = t_eval;

    function dNdt = rate_eqs(t, N)
        pump = R_peak * exp(-((t - pulse_center)/pulse_width).^2);
        dNdt = [
            -pump*N(1) + g6*N(6) + g5*N(5) + g4*N(4) + g3*N(3) + g2*N(2);  % N1
             g6*N(6) + g5*N(5) + g4*N(4) + g3*N(3) - g2*N(2);              % N2
             g6*N(6) + g5*N(5) + g4*N(4) - 2*g3*N(3);                      % N3
             g6*N(6) + g5*N(5) - 3*g4*N(4);                                % N4
             g6*N(6) - 4*g5*N(5);                                          % N5
             pump*N(1) - 5*g6*N(6)                                         % N6
        ];
    end
end
