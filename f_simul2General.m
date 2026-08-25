function T = f_simul2General(param, y_init, add_noise, show_plots, show_warnings, show_results)
% Run one simulation of the replicator dynamics for 2 MGEs and 1 host.
% Defense can be encoded in the host chromosome and/or in any (or both) of the MGEs.
% Author: Jaime Iranzo
%
% Input: 
% - Parameter vector: [b,c1,c2,k1,k2,kp,d,rdc,bratio,fsup].
% - Initial condition: [H,Ha,Hb,Hab,A,B,AB,Ab,Ba,HaB,HaBa,HbA,HbAb].
% - Add noise (true/false): add some noise to the initial condition (1% uniform noise appied only to non-zero classes)
% - show_plots (true/false)
% - show_warnings (true/false)
% - show_results (true/false)
%
% Parameters in parameter vector:
%   b         Infection rate
%   c1        Average cost of single MGE
%   c2        Cost of 2 MGE
%   k1        Cost of immunity encoded by the chromosome against a single MGE
%   k2        Cost of immunity encoded by the chromosome against both MGE
%   kp        Cost of immunity encoded by the MGE
%   d         Loss rate of MGE and chromosome-encoded defense
%   rdc       Relative difference between the cost of both MGEs (cB - cA)/(cB + cA) 
%   bratio    Ratio between the per-MGE transfer rates from coinfected and single-infected hosts (b2/b)
%   fsup      1/0 if arrival of an MGE that has a defense system against the resident MGE leadst to target replacement (1) or host death (0)
%
% Initial condition:
% H = x(1);     % Non-immune, MGE-free host
% Ha = x(2);    % Immune, MGE-free host (immunity against A)
% Hb = x(3);    % Idem, immunity against B
% Hab = x(4);   % MGE-free host with immunity against A and B
% A = x(5);     % Host with MGE class A
% B = x(6);     % Host with MGE class B
% AB = x(7);    % Host with MGE classes A and B
% Ab = x(8);    % Host with MGE class A encoding immunity against B
% Ba = x(9);    % Host with MGE class B encoding immunity against A
% HaB = x(10);    % Host with immunity against A harboring MGE B
% HaBa = x(11);   % Host with immunity against A harboring MGE B that also has immunity against A
% HbA = x(12);    % Host with immunity against B harboring MGE A
% HbAb = x(13);   % Host with immunity against B harboring MGE A that also has immunity against B
%
% Output:
% T = [MeanY', MeanFitness, Pstrong, Pfirst, flag_constantFFT, flag_multi_FFTstrong, flag_multi_FFTlong, flag_multi_FFTall];
% - MeanY: Mean composition, ordered as [H,Ha,Hb,Hab,A,B,AB,Ab,Ba,HaB,HaBa,HbA,HbAb]
% - Mean fitness calculated over a period. This may not be reliable in chaotic systems
% - Pstrong: Period, based on the strongest signal in the fast Fourier transform (FFT)
% - Pfirst: Period, based on the first peak (longest periodicity) in the FFT
% - flag_constantFFT: constant stationary state
% - flag_multi_FFTstrong: Different periods (strongest FFT signal) for each class. Indicative of complex dynamics.
% - flag_multi_FFTlong: Different periods (first FFT signal) for each class. Indicative of complex dynamics.
% - flag_multi_FFTall: Different periods based on the criterion (strongest or longest-period FFT signal). Indicative of complex dynamics.
%
% Example
% param = [0.25,0.2,0.4,0.25,0.3,1,0,1,0];
% x_init = [1;0.1;0.1;0.1;1;1;0;0;0;0;0;0;0];
% T = f_simu2(param,x_init,true,true,true,true);

%% Parameter values
b = param(1);   % Infection rate
c1 = param(2);  % Cost of single MGE
c2 = param(3);  % Cost of 2 MGE
k1 = param(4);  % Cost of immunity encoded by the chromosome against a single MGE
k2 = param(5);  % Cost of immunity encoded by the chromosome against both MGE
kp = param(6);  % Cost of immunity encoded by the MGE
d = param(7);   % MGE and chromosome-encoded defense loss rate
rdc = param(8); % Heterogeneity of fitness costs across MGEs
bratio = param(9);   % Ratio between the per-MGE transfer rates from coinfected and single-infected hosts (b2/b)
fsup = param(10);    % 1/0 if arrival of an MGE that has a defense system against the resident MGE leads to target replacement (1) or host death (0)
m = 0;          % Migration (arrival) of MGE classes A and B

% Time span
tspan = [0 20000];

%% Initial condition
y0 = y_init;

addnoise = add_noise;
if addnoise
    y0(y0>0) = y0(y0>0) + 0.01*rand(size(y0(y0>0)));
    y0(y0<0) = 0;
end
y0 = y0/sum(y0);

%% Integrate
param = [b;c1;c2;k1;k2;kp;d;rdc;bratio;fsup;m];
sol = ode45(@(t,x) myRepEq2(x,param),tspan,y0);

%% Evaluate
%t = linspace(0.85*tspan(2),tspan(2),1500);
t = linspace(0.95*tspan(2),tspan(2),500);
%t = linspace(20,1000,500);
y = deval(sol,t);

%% Plot
cats = {'H','Ha','Hb','Hab','A','B','AB','Ab','Ba','HaB','HaBa','HbA','HbAb'};
hostpalette = cbrewer2('paired',12);
hostpalette = [hostpalette; 0,0,0];
f0 = all(y<1e-10,2);  % Plot only classes that are not all zero
yy = y(~f0,:);
if show_plots
    figure
    tiledlayout(2,1,'TileSpacing','loose','Padding','compact')
    ax(1) = nexttile;
    plot(ax(1),t,yy);
    colororder(hostpalette(~f0,:));
    ylim([-0.01 1.05*max(max(yy))])
    ylabel('Rel. abundance')
    legend(cats(~f0),'Location','eastoutside')
end

%% Obtain average fitness per MGE class
Fitness = zeros(1,size(y,2));
for ii = 1:size(y,2)
    x = y(:,ii);
    x(x<1e-10) = 0;
    dxdy = myMeanFitness2(x,param);
    Fitness(ii) = dxdy;
end
if show_plots
    ax(2) = nexttile;
    plot(ax(2),t,Fitness)
    if min(Fitness) > 0
        al0 = 0.95*min(Fitness);
    else
        al0 = 1.05*min(Fitness);
    end
    if max(Fitness) > 0
        al1 = 1.05*max(Fitness);
    else
        al1 = 0.95*max(Fitness);
    end
    if all(Fitness == 0)
        al0 = -0.01;
        al1 = 0.01;
    end
    ylim([al0 al1])
    ylabel('Fitness')
end

%% Find period using fast Fourier transform
Fs = 1/(mean(diff(t)));  % Sampling frequency
L = size(y,2);     % Length
f = Fs/L*(0:(L/2));      % FFT sampled frequencies
%q = fft(Fitness - mean(Fitness));  % FFT based on Fitness
%P1 = abs(q(1:L/2+1));
q = fft(yy - mean(yy,2),[],2);      % FFT based on relative abundances
P1 = abs(q(:,1:L/2+1));
if show_plots
    figure
    plot(f,P1)
    colororder(hostpalette(~f0,:));
    xlabel('Frequency'); ylabel('FFT')
    legend(cats(~f0),'Location','eastoutside')
end

[maxvalfft,maxfft] = max(P1,[],2);
flag_multi_FFTstrong = 0;
if ~all(diff(maxfft)==0)    
    flag_multi_FFTstrong = 1;
end
[~,ix] = max(maxvalfft); 
maxfft = maxfft(ix);
Pstrong = 1/f(maxfft);   % Period of the strongest signal

ww = zeros(size(P1,1),1);
for ii = 1:size(P1,1)
    [~,w] = findpeaks(P1(ii,:),'MinPeakProminence',0.01);
    if isempty(w)
        ww(ii) = 0;
    else
        ww(ii) = w(1);
    end
end
flag_multi_FFTlong = 0;
if all(ww == 0)
    flag_constantFFT = 1;
    Pstrong = 1/f(size(P1,2));
    Pfirst = Pstrong;
else
    if ~all(diff(ww)==0)
        flag_multi_FFTlong = 1;
    end
    ww = min(ww(ww>0));
    Pfirst = 1/f(ww);      % Longest detected period
    flag_constantFFT = 0;
end

flag_multi_FFTall = 0;
if ~(Pfirst == Pstrong) && ~flag_constantFFT
    flag_multi_FFTall = 1;
end

%% Obtain the mean fitness and composition over a cycle
cycle_length = round(Pstrong*Fs);
mF = zeros(L-cycle_length,1);
mY = zeros(length(cats),L-cycle_length);
for ii = 1:(L-cycle_length)
    mF(ii) = mean(Fitness(ii:(ii+cycle_length-1)));
    mY(:,ii) = mean(y(:,ii:ii+cycle_length-1),2);
end
MeanFitness = mean(mF);
MeanY = mean(mY,2);
MeanY(MeanY < 1e-10) = 0;

%% Correct period length for constant values
if flag_constantFFT
    Pstrong = 0;
    Pfirst = 0;
end

%% Warnngs
if show_warnings
    if flag_constantFFT
        warning('No peaks found in FFT: assuming constant fitness')
    else
        if flag_multi_FFTstrong
            warning('The strongest peak in FFT is not the same for all classes. Keeping the strongest peak of all')
        end
        if flag_multi_FFTlong
            warning('The longest period in FFT is not the same for all classes. Keeping the longest of all')
        end
        if flag_multi_FFTall
            warning('The strongest signal in FFT does not correspond to the longest detected period. Check the FFT')
        end
    end
end

%% Show results
if show_results
    fprintf('Strongest period: %f\nLongest period: %f\n',Pstrong,Pfirst)
    fprintf('Mean Fitness: %f\n',MeanFitness)
    fprintf('Initial composition:\n');
    disp(array2table(y0','VariableNames',cats));
    fprintf('Mean composition:\n');
    disp(array2table(MeanY','VariableNames',cats));
end

%% Output
T = [MeanY', MeanFitness, Pstrong, Pfirst, flag_constantFFT, flag_multi_FFTstrong, flag_multi_FFTlong, flag_multi_FFTall];






