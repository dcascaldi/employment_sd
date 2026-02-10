%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Replication files of the paper
% "Pandemic Priors", Cascaldi-Garcia, D.
%
% and
%
% "Model Perspectives on Supply and Demand Factors behind a Soft Labor
% Market" (Danilo Cascaldi-Garcia and Camilo Morales-Jiménez)
%
% Use of code for research purposes is permitted as long as proper
% reference to source is given
%
% Danilo Cascaldi-Garcia
%
% September/2025
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; close all; clc

set(0,'defaulttextinterpreter','latex');set(0,'defaultLegendInterpreter','latex');set(0,'defaultAxesTickLabelInterpreter','latex');

addpath('data');
addpath('functions');
warning('off','MATLAB:mir_warning_maybe_uninitialized_temporary'); % Turn off warnings about temporary variables

sample_start = datetime(1990,1,1); % Sample start
sample_end = datetime(2025,8,1); % Sample end

% =========================================================================
% User options
% =========================================================================

% ------------------------------------------------------------------------- % Options for VAR
shocks = {'Employment demand','Employment supply'};
covid_periods = 4;                                                          % Number of COVID-19 periods for time dummmies, starting from March/2020; set to zero for no COVID-19 dummies
last_months = 46;                                                           % For recent plotting
nAR = 6;                                                                    % Lags of the VAR
constant = 1;                                                               % 1 --> add intercepts, 0 --> no intercepts
rps = 10000;                                                                % Number of coefficient draws
test_stab = 1;                                                              % 0 --> all posterior draws, 1 --> only stationary draws
nimp = 18;                                                                  % IRF horizon
bands = [50 16 84];                                                         % Coverage bands
savefigures = 1;                                                            % 1 --> Save figures as .PNG
% ------------------------------------------------------------------------- % Specify parameters of the Pandemic Priors
lambda = 999;                                                               % degree of overall prior tightness; 999 = optimal
epsilon = 0.001;                                                            % prior for the constant
phi = 999;                                                                  % prior for the pandemic; 999 = optimal, 0.001 = uninformative


% =========================================================================
% Load Data
% =========================================================================
% Load data from Data.csv
data_table = readtable('data/Data.csv');

% Extract variables - Pt = PCEPI, Lt = USPRIV, Wt = AHETPI (FRED mnemonics
% (https://fred.stlouisfed.org/)
Pt = data_table.PCEPI;
Lt = data_table.USPRIV;
Wt = data_table.AHETPI;

% Create date vectors from the first column
% The dates are in format M/D/YYYY
date_strings = data_table{:,1};
PtD = datetime(date_strings, 'InputFormat', 'M/d/yyyy');
LtD = PtD;  % Same dates for all variables
WtD = PtD;  % Same dates for all variables

% ------------------------------------------------------------------------- % Compute REAL WAGES
j1=ismember(PtD,WtD); j2=ismember(WtD,PtD);                                 % find common observations
RWt=Wt(j2)./(fun_smooth(Pt(j1),12)/Pt(end));  RWtD=PtD(j1);                % Real Wages
dRWt=100*((RWt(2:end,:)./RWt(1:end-1,:))-1);                                % Growth rates
dRWtD=RWtD(2:end);                                                          % dates growth rate real wages
% ------------------------------------------------------------------------- % Interpolate Employment during Covid period
J=find(year(LtD)==2020); Lt(:,2)=Lt(:,1);
step=(Lt(J(10),2)-Lt(J(3),2))/7;        
Lt(J(4:9),2)=Lt(J(3),2)+step*(1:6)';                                        % Interpolate Covid period
% ------------------------------------------------------------------------- % Take out TV mean from employment
Lt_level = Lt(:,1);
dLt_level = Lt(2:end,1)-Lt(1:end-1,1);
dLt=100*((Lt(2:end,:)./Lt(1:end-1,:))-1);                                   % Growth rates
dLt(:,3)=fun_smooth(dLt(:,2),120);                                          % avg 120 rolling
dLt(:,4)=dLt(:,1)-dLt(:,3);                                                 % de-meaned employment
dLtD=LtD(2:end);                                                            % dates for employment growth
j1=ismember(dLtD,dRWtD); j2=ismember(dRWtD,dLtD);                           % find common observations
dLt=dLt(j1,:); dLtD=dLtD(j1); dLt_level=dLt_level(j1);
Lt_level = Lt_level(j1,:);
dRWt=dRWt(j2,:); dRWtD=dRWtD(j2);

% =========================================================================
% Data and sample selection
% =========================================================================

time_vec = dRWtD;                                                           % Date vectors
data_all = [dLt(:,4) dRWt];                                                 % Employment and real wages
data_trend_emp = dLt(:,3);
data_trend_wag = 0*data_trend_emp;
dl = length(time_vec);
di = 1;
time_vec = time_vec(di:dl);
emp_diff = dLt_level(di:dl,:);
data = data_all(di:dl,:);
Yname = {'Private employment','Real wages'};
emp_idx = 1; wag_idx = 2;

% ------------------------------------------------------------------------- % Re-sample everything
data = data(find(time_vec==sample_start):find(time_vec==sample_end),:);
data_trend_emp = data_trend_emp(find(time_vec==sample_start):find(time_vec==sample_end),:);
data_trend_wag = data_trend_wag(find(time_vec==sample_start):find(time_vec==sample_end),:);
emp_diff = emp_diff(find(time_vec==sample_start):find(time_vec==sample_end),:);
Lt_level = Lt_level(find(time_vec==sample_start):find(time_vec==sample_end),:);
time_vec = time_vec(find(time_vec==sample_start):find(time_vec==sample_end));

time_vec = time_vec(nAR+1:end);
data_trend_emp = data_trend_emp(nAR+1:end,:);
data_trend_wag = data_trend_wag(nAR+1:end,:);
emp_diff = emp_diff(nAR+1:end,:);
Lt_level = Lt_level(nAR+1:end,:);
nshocks = size(shocks,2);                    % Number of identified shocks
delta = zeros(1,size(data,2)); % Prior mean of 0 for all variables
shocks_vec = [1 2];

% =========================================================================
% Preparing the data
% =========================================================================
Yraw = data;
[Traw, nvar] = size(Yraw); Y1 = Yraw;
for ii=1:nAR; Ylag(nAR+1:Traw,(nvar*(ii-1)+1):nvar*ii)=Y1(nAR+1-ii:Traw-ii,1:nvar); end
if constant==1; X1 = [Ylag(nAR+1:Traw,:) ones(Traw-nAR,1)]; else; X1 = Ylag(nAR+1:Traw,:); end

difference_original = data(nAR+1:end,:) + [data_trend_emp data_trend_wag];


% =========================================================================
% COVID-19 time dummies
% =========================================================================
X1 = [X1, zeros(size(X1,1),covid_periods)];
covid_ind = find(time_vec==datetime(2020,3,1)); % COVID Index
X1(covid_ind:covid_ind+covid_periods-1,end-covid_periods+1:end) = eye(covid_periods);

% =========================================================================
% Finalizing data
% =========================================================================
[Traw3, K] = size(X1); Y1 = Y1(nAR+1:Traw,:); T = Traw - nAR; Y = Y1; X = X1;

% =========================================================================
% Dummy observation priors and posterior mean
% =========================================================================
if nAR>1; mus=mean(Yraw(1:nAR,:)); elseif nAR==1; mus=Yraw(1,:); end
tau = 10*lambda;
A_OLS = (X'*X)\(X'*Y); a_OLS = A_OLS(:);
SSE = (Y - X*A_OLS)'*(Y - X*A_OLS); SIGMA_OLS = SSE./(T-K);
RESID_OLS = (Y - X*A_OLS); VCV_OLS=cov(RESID_OLS,1);
if lambda ==999
    phi_temp = [0.001, 0.01, 0.025, 0.050, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40,...
        0.45, 0.50, 0.75, 1, 2, 5]; % Grid for phi
    lambda_temp = [0.001, 0.01, 0.025, 0.050, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40,...
        0.45, 0.50, 0.75, 1, 2, 5]; % Grid for lambda
    if covid_periods >0
        if phi ==999 % Optimal phi
            LambdaTest = zeros(length(lambda_temp),2);
            for hh=1:length(lambda_temp)
                PhiTest = zeros(length(phi_temp),1);
                parfor jj=1:length(phi_temp)
                    PhiTest(jj)=OptimalPhi(X,Y,Yraw,nAR,constant,delta,lambda_temp(hh),tau,epsilon,phi_temp(jj),covid_periods);
                    fprintf('Density(%.3f) = %g\n',phi_temp(jj),PhiTest(jj));
                end
                [Density, GridPosition] = max(PhiTest);
                LambdaTest(hh,:) = [Density,phi_temp(GridPosition)];
            end
            [Density, GridPosition] = max(LambdaTest(:,1));
            phi_use = LambdaTest(GridPosition,2);
            lambda = lambda_temp(GridPosition);
            fprintf('Optimal lambda and phi for the model are %g. and %g.\n',lambda,phi_use);
        end
    else
        LambdaTest = zeros(length(lambda_temp),1);
        for hh=1:length(lambda_temp)
            LambdaTest(hh)=OptimalPhi(X,Y,Yraw,nAR,constant,delta,lambda_temp(hh),tau,epsilon,0,covid_periods);
            fprintf('Density(%.3f) = %g\n',lambda_temp(hh),LambdaTest(hh));
        end
        [Density, GridPosition] = max(LambdaTest);
        lambda = lambda_temp(GridPosition);
        fprintf('Optimal lambda for the model is %g.\n',lambda);
        phi_use = phi;
    end
else
    if covid_periods >0
        if phi ==999 % Optimal phi
            phi_temp = [0.001, 0.01, 0.025, 0.050, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40,...
                0.45, 0.50, 0.75, 1, 2, 5]; % Grid for phi
            PhiTest = zeros(length(phi_temp),1);
            for jj=1:length(phi_temp)
                PhiTest(jj)=OptimalPhi(X,Y,Yraw,nAR,constant,delta,lambda,tau,epsilon,phi_temp(jj),covid_periods);
                fprintf('Density(%.3f) = %g\n',phi_temp(jj),PhiTest(jj));
            end
            [Density, GridPosition] = max(PhiTest);
            phi_use = phi_temp(GridPosition);
            fprintf('Optimal phi for the model is %g.\n',phi_use);
        end
    else
        phi_use = phi;
    end
end
% =========================================================================
% Pandemic Priors and posterior mean
% =========================================================================
[Xst, Yst, xd, yd] = pandemicpriors(X,Y,Yraw,nAR,constant,delta,lambda,tau,epsilon,phi_use,covid_periods);
XXst = xd'*xd + X'*X;
invXXst = (XXst)\eye(size(XXst,2)); % inv(XXst)
XYst = xd'*yd + X'*Y;
V_post = invXXst; A_post = invXXst*XYst; a_post = A_post(:);

if constant == 1
    Mhat=A_post(1:end-1,:)'; M_OLS = A_OLS(1:end-1,:)'; RESID = (Yst - Xst*A_post);
    SSE_post = RESID'*RESID; VCV=cov(RESID,1);
elseif constant == 0
    Mhat=A_post(:,:)'; M_OLS = A_OLS(:,:)'; RESID = (Yst - Xst*A_post);
    SSE_post = RESID'*RESID; VCV=cov(RESID,1);
end

% =========================================================================
% Posterior draws and IRFs
% =========================================================================
discarded = 0; jj=1; T=size(Xst,1); [T_tot,m_tot] = size(data);
v0=m_tot+2; v1=size(Xst,1)+2-size(Xst,2);
mstar = A_post(:); xx=Xst'*Xst;
ixx=xx\eye(size(xx,2));  %inv(X0'X0)

A_companion_T = zeros(rps,nvar*nAR,nvar*nAR);
A0hat_T = zeros(rps,nvar,nvar);
nbeta_T = zeros(rps,nAR*nvar+covid_periods+1,nvar);
Sigma_T = zeros(rps,nvar,nvar);
D_T = zeros(rps,nvar,nvar);
outs = zeros(nshocks,rps,nimp,nvar);
vdraws = nan(length(Y),nvar,rps);
sign_discarded = zeros(rps,1);
parfor iii=1:rps
    control_restr = 0;
    while control_restr == 0
        [A_companion_dr,A0hat_dr,nbeta_dr,sigmarep,discarded] = posterior_draws(SSE_post, v1, A_post, ixx, nvar, nAR, covid_periods, constant, test_stab);
        [outs_dr,vdraws_dr,D_dr] = ident_and_irfs( Y, X, nshocks, nimp, nvar, nAR, A0hat_dr, A_companion_dr, nbeta_dr, shocks_vec);
        % Define conditions
        cond_acc = 1;
        % First shock is demand
        if outs_dr(1,1,emp_idx)<0
            outs_dr(1,:,:) = outs_dr(1,:,:)*(-1);
            vdraws_dr(:,1) = vdraws_dr(:,1)*(-1);
            D_dr(:,1) = D_dr(:,1)*(-1);
        end
        cond_acc = cond_acc*((outs_dr(1,1,emp_idx)*outs_dr(1,1,wag_idx))>0);
        % Second shock is supply
        if outs_dr(2,1,emp_idx)<0 % Positive on employment
            outs_dr(2,:,:) = outs_dr(2,:,:)*(-1);
            vdraws_dr(:,2) = vdraws_dr(:,2)*(-1);
            D_dr(:,2) = D_dr(:,2)*(-1);
        end
        cond_acc = cond_acc*((outs_dr(2,1,emp_idx)*outs_dr(2,1,wag_idx))<0); % Negative on wages

        if cond_acc == 1 % Conditions satisfied
            A_companion_T(iii,:,:) = A_companion_dr; A0hat_T(iii,:,:) = A0hat_dr;
            nbeta_T(iii,:,:) = nbeta_dr; Sigma_T(iii,:,:) = sigmarep;
            outs(:,iii,:,:) = outs_dr; vdraws(:,:,iii) = vdraws_dr;
            D_T(iii,:,:) = D_dr;
            control_restr = 1;
        else % Keep trying
            sign_discarded(iii) = sign_discarded(iii) + 1;
            continue
        end
    end
end

% =========================================================================
% Residual draws
% =========================================================================
vmed = mean(vdraws,3); % median values of the shocks
corr_all = NaN(rps,1);
parfor iii=1:rps
    corr_temp = corr(vdraws(:,:,iii));
    corr_all(iii) = corr_temp(1,2);
end
% Display the results
fprintf('Mean of the correlation of shocks: %.02f\n', mean(corr_all));
fprintf('Standard deviation of the correlation of shocks: %.02f\n', std(corr_all));
fprintf('Kept %.02f percent of the draws\n', (rps/(sum(sign_discarded)+rps))*100);

% =========================================================================
% Historical decomposition
% =========================================================================
bvar_.vdraws = vdraws;
bvar_.Phi_draws = nbeta_T;
bvar_.Sigma_draws = Sigma_T;
bvar_.N = nvar; bvar_.lags = nAR;
bvar_.data = Y; bvar_.XX = X;
bvar_.D_draws = D_T;
options = [];
[yDecomp,v] = histdecomp(bvar_,options);

% =========================================================================
% Figure
% =========================================================================
DD=time_vec(end-last_months:end);

ShockNames = ['Historical average' shocks];
dem_decomp = squeeze(yDecomp(:,:,1));
sup_decomp = squeeze(yDecomp(:,:,2));
det_decomp = squeeze(yDecomp(:,:,end));
tot_decomp_emp = [det_decomp(:,emp_idx),dem_decomp(:,emp_idx),sup_decomp(:,emp_idx)];
tot_decomp_wag = [det_decomp(:,wag_idx),dem_decomp(:,wag_idx),sup_decomp(:,wag_idx)];
if covid_periods >0
    covid_decomp_temp = squeeze(yDecomp(:,:,nvar+1:nvar+covid_periods));
    covid_decomp = squeeze(sum(covid_decomp_temp,3));
    ShockNames = [ShockNames 'COVID-19'];
    tot_decomp_emp = [tot_decomp_emp,covid_decomp(:,emp_idx)];
    tot_decomp_wag = [tot_decomp_wag,covid_decomp(:,wag_idx)];
else
    covid_decomp = zeros(size(det_decomp));
end

res_decomp = zeros(size(det_decomp));
sd_selec = [2 3];


% ------------------------------------------------------------------------- % Define colors as a matrix
colors = [1, 0.7, 0.4;      % light orange
    0.6, 0.8, 1;      % light blue
    0.7, 0.9, 0.7;    % light green
    0.8, 0.7, 0.9;    % light purple
    0.7, 0.7, 0.7];   % gray
font_size = 14;

% ------------------------------------------------------------------------- % Employment changes, 3-month average
rate_3 = 3; rate_ar = 12;
tot_decomp_emp_trend = tot_decomp_emp;
tot_decomp_emp_trend(:,3) = tot_decomp_emp(:,1) + tot_decomp_emp(:,3) + data_trend_emp;
tot_decomp_emp_trend(:,1) = zeros(size(tot_decomp_emp_trend,1),1);
% Re-construct the employment change
% First, we need the whole level, and we need the level before the sample
emp_lev = [Lt_level(1)/(1+Y(1,emp_idx)/100);Lt_level(1:end-1)];
% Now, transform the decomp to level
tot_decomp_emp_trend_temp = NaN(size(tot_decomp_emp_trend));
for jj = 1:size(tot_decomp_emp_trend,1)
    for rr = 1:size(tot_decomp_emp_trend,2)
        tot_decomp_emp_trend_temp(jj,rr) = tot_decomp_emp_trend(jj,rr)./100*emp_lev(jj);
    end
end
tot_decomp_emp_trend = tot_decomp_emp_trend_temp;
ddd_temp = emp_diff;
ddd = fun_smooth(ddd_temp,rate_3);
bbb = fun_smooth(tot_decomp_emp_trend,rate_3);

std_employment = std(bbb); mean_employment = mean(bbb); mean_employment_data = mean(ddd);
emp_compare = bbb(end,:);

ZZ=bbb(end-last_months:end,:);
SizeY=[min(sum(ZZ.*(ZZ<0),2)) max(sum(ZZ.*(ZZ>0),2))];                      % Define size ofY-axis
SizeY(1)=fun_round(SizeY(1),1,0,10); SizeY(2)=fun_round(SizeY(2),2,0,10);
Ytick=SizeY(1):100:SizeY(2);

%%
figure('Name', [Yname{emp_idx}]);
set(gcf, 'Units', 'centimeters', 'PaperPositionMode', 'auto');
set(gcf, 'PaperOrientation','portrait', 'Position',  [10   3   20   10.4]);
set(gca, 'Units','normalized','Position',[0.02 0.075 0.925 0.85]);
set(gca,'YAxisLocation','right')
hold on
h1 = bar(DD,ZZ,'stacked');
for i = 1:length(h1); h1(i).FaceColor = colors(i,:); end
pl1=plot(DD,ddd(end-last_months:end,:) ,"Color",'black',LineWidth=2);
hold off; box on;
xlim([DD(1)-30 DD(end)+30]); ylim(SizeY); set(gca,'ytick',Ytick); % Specify axis and ticks
grid
set(gca,'FontSize',12);
legend([h1(2:end) pl1],cat(2,ShockNames(2:end),Yname{1}),'location','NE'); %legend boxoff;
text(.975,1.05,'3-month avg, 1000s','HorizontalAlignment','right','VerticalAlignment','top',...
    'Units', 'normalized', 'fontsize',12)

%%

if savefigures ==1
    % Create a table with your data
    Table_save = table(time_vec, bbb, ddd);
    % Save to Excel
    writetable(Table_save, 'output/employment_decomp.xlsx');
end
% ------------------------------------------------------------------------- % Wage, 3-month average, a.r.
tot_decomp_wag_trend = tot_decomp_wag;
tot_decomp_wag_trend(:,1) = tot_decomp_wag(:,1) + data_trend_wag;
bbb = fun_smooth(tot_decomp_wag_trend,rate_3).*rate_ar;
ddd = fun_smooth(Y(:,wag_idx)+data_trend_wag,rate_3).*rate_ar;

ZZ=bbb(end-last_months:end,:);
SizeY=[min(sum(ZZ.*(ZZ<0),2)) max(sum(ZZ.*(ZZ>0),2))];                      % Define size ofY-axis
SizeY(1)=fun_round(SizeY(1),1,1,5); SizeY(2)=fun_round(SizeY(2),2,1,5);
Ytick=SizeY(1):1:SizeY(2);                                                  % custom y-ticks
figure('Name', [Yname{wag_idx}]);
set(gcf, 'Units', 'centimeters', 'PaperPositionMode', 'auto');
set(gcf, 'PaperOrientation','portrait', 'Position',  [10   3   20   10.4]);
set(gca, 'Units','normalized','Position',[0.02 0.075 0.925 0.875]);

set(gca,'YAxisLocation','right')
hold on
h1 = bar(DD,ZZ,'stacked');
for i = 1:length(h1); h1(i).FaceColor = colors(i,:); end
pl1=plot(DD,ddd(end-last_months:end,:) ,"Color",'black',LineWidth=2);
hold off; box on;
xlim([DD(1)-30 DD(end)+30]); ylim(SizeY); set(gca,'ytick',Ytick); %
grid
set(gca,'FontSize',12);
legend([h1 pl1],cat(2,ShockNames,Yname{2}),'location','SE');
text(.975,1.05,'3-month avg, \% a.r.','HorizontalAlignment','right','VerticalAlignment','top',...
     'Units', 'normalized', 'fontsize',12)

if savefigures ==1
    % Create a table with your data
    Table_save = table(time_vec, bbb, ddd);
    % Save to Excel
    writetable(Table_save, 'output/wage_decomp.xlsx');
end


%% Save figures
if savefigures ==1
    h = get(0,'children'); h = sort(h);
    output_folder = 'output/';
    for i=1:length(h)
        filename = fullfile(output_folder, get(h(i),'Name'));
        saveas(h(i), filename, 'png');
    end
end