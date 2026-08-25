function dxdt = myRepEq2(x,param)
% Replicator equation for two MGE with possibility of immunity.
% General model
% Assumptions:
% 1. The cost of MGE can grow superlinearly with the number of MGE.
% 2. Immunity is separately acquired for each MGE. The cost of immunity is
% the same for each MGE. The cost of double immunity is not necessarily
% twice the cost of single immunity.
% 3. The cost of immunity can be different if it is encoded in the chromosome
% or in an MGE.%
% 4. An MGE A with immunity against another MGE B can replace B if it
% infects a host that already harbors B. Alternatively, it can just kill
% the host (lethal autoimmunity). The outcome depends on parameter fsup
% (1/0)%
% 5. Superinfection exclusion: a host can only contain 1 copy of each MGE
% (regardless of whether they do or do not harbor defense systems).
% 6.The per-MGE infectivity of hosts with both MGE (A and B) can be
% different than in hosts with a single MGE. This is given by parameter b2.
% If b2=b, the transmission rate per MGE is independent of the coinfection
% state. If b2=b/2, the transmission rate per host is independent of the
% coinfection state.
% 7. Large deletions can lead to the loss of defense and MGE from the
% chromosome.
% 8. Unequal cost for each MGE.

% Get parameters
b = param(1);   % Infection rate
c1 = param(2);  % Cost of single MGE (mean)
c2 = param(3);  % Cost of 2 MGE
k1 = param(4);  % Cost of immunity encoded by the chromosome against a single MGE
k2 = param(5);  % Cost of immunity encoded by the chromosome against both MGE
kp = param(6);  % Cost of immunity encoded by the MGE
d = param(7);   % MGE and chromosome-encoded defense loss rate
reldiffc = param(8); % Relative difference in the fitness cost of both MGEs: (cB-cA)/(cB+cA)
bratio = param(9);   % Ratio between the per-MGE transfer rates from coinfected and single-infected hosts (b2/b)
fsup = param(10);    % 1/0 if arrival of an MGE that has a defense system against the resident MGE leads to target replacement (1) or host death (0)
m = param(11);       % Migration (arrival) of MGE classes A and B

cA = c1 * (1 - reldiffc);
cB = c1 * (1 + reldiffc);
b2 = bratio * b;

% Get variables
x(x<0) = 0;
x = x/sum(x); % Normalize, just in case

H = x(1);     % Non-immune, MGE-free host
Ha = x(2);    % Immune, MGE-free host (immunity against A)
Hb = x(3);    % Idem, immunity against B
Hab = x(4);   % MGE-free host with immunity against A and B

A = x(5);     % Host with MGE class A
B = x(6);     % Host with MGE class B
AB = x(7);    % Host with MGE classes A and B
Ab = x(8);    % Host with MGE class A encoding immunity against B
Ba = x(9);    % Host with MGE class B encoding immunity against A

HaB = x(10);    % Host with immunity against A harboring MGE B
HaBa = x(11);   % Host with immunity against A harboring MGE B that also has immunity against A
HbA = x(12);    % Host with immunity against B harboring MGE A
HbAb = x(13);   % Host with immunity against B harboring MGE A that also has immunity against B

% Calculate fitness. 

F_H = H * (1 - b * (A + B + Ab + Ba + HaB + HaBa + HbA + HbAb) - 2 * b2 * AB) + d * (Ha + Hb + A + B + Ab + Ba);
F_Ha = Ha * (1 - k1 - b * (B + Ba + HaB + HaBa) - b2 * AB - d) + d * (Hab + HaB + HaBa);
F_Hb = Hb * (1 - k1 - b * (A + Ab + HbA + HbAb) - b2 * AB - d) + d * (Hab + HbA + HbAb);
F_Hab = Hab * (1 - k2 - 2*d);

F_A = A * (1 - cA + b * H - b * (B + Ba + HaB + HaBa) - b2 * AB - d) + H * (b2 * AB + b * HbA) + d * (AB + HbA) + m;
F_B = B * (1 - cB + b * H - b * (A + Ab + HbA + HbAb) - b2 * AB - d) + H * (b2 * AB + b * HaB) + d * (AB + HaB) + m;
F_AB = AB * (1 - c2 + b2 * (A + B) - 2*d) + b * (2 * A * B + A * HaB + B * HbA);
F_Ab = Ab * (1 - cA - kp + b * (H + fsup * B) - d) + b * HbAb * (H + fsup * B) + d*HbAb;
F_Ba = Ba * (1 - cB - kp + b * (H + fsup * A) - d) + b * HaBa * (H + fsup * A) + d*HaBa;

F_HaB = HaB * (1 - cB - k1 + b * Ha - 2*d) + Ha * (b * B + b2 * AB);
F_HaBa = HaBa * (1 - cB - k1 - kp + b * Ha - 2*d) + b * Ha * Ba;
F_HbA = HbA * (1 - cA - k1 + b * Hb - 2*d) + Hb * (b * A + b2 * AB);
F_HbAb = HbAb * (1 - cA - k1 - kp + b * Hb - 2*d) + b * Hb * Ab;

% Mean fitness
Fmean = F_H + F_Ha + F_Hb + F_Hab +...
    F_A + F_B + F_AB + F_Ab + F_Ba +...
    F_HaB + F_HaBa + F_HbA + F_HbAb;

% Calculate derivatives
%dx = Fx - x*Fmean
dH = F_H - H * Fmean;
dHa = F_Ha - Ha * Fmean;
dHb = F_Hb - Hb * Fmean;
dHab = F_Hab - Hab * Fmean;

dA = F_A - A * Fmean;
dB = F_B - B * Fmean;
dAB = F_AB - AB * Fmean;
dAb = F_Ab - Ab * Fmean;
dBa = F_Ba - Ba * Fmean;

dHaB = F_HaB - HaB * Fmean;
dHaBa = F_HaBa - HaBa * Fmean;
dHbA = F_HbA - HbA * Fmean;
dHbAb = F_HbAb - HbAb * Fmean;

dxdt = [dH;dHa;dHb;dHab;...
    dA;dB;dAB;dAb;dBa;...
    dHaB;dHaBa;dHbA;dHbAb];
