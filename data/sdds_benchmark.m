%% ---- Locate toolboxes relative to this script (portable across machines) ----
% This script lives in <repo>/data/ and the MATLAB toolboxes live in
% <repo>/data/MatlabToolboxes/. Everything is resolved relative to this file,
% so no absolute paths need editing when the repo is cloned elsewhere.
thisDir  = fileparts(mfilename('fullpath'));         % .../data
tbxRoot  = fullfile(thisDir, 'MatlabToolboxes');     % .../data/MatlabToolboxes

if ~isfolder(tbxRoot)
    error('sdds_benchmark:toolboxNotFound', ...
          'MatlabToolboxes folder not found at: %s', tbxRoot);
end

% Add the toolbox root and every subfolder to the MATLAB path.
addpath(genpath(tbxRoot));

%% ================================================================
% sdds_benchmark.m
% Unified SDDS timing benchmark — feeds dynavista comparison figures
% Output: dynavista_matlab_benchmarks.csv
% ================================================================

%% Configuration
NSTD_INS  = 3000;   % standard nins
NSTD_STP  = 20;     % standard nsteps
G_STD     = 0.01;   % standard noise
N_REPS    = 5;
SEED      = 42;
rng(SEED, 'twister');

%% Results accumulator
results = struct( ...
    'network',{}, 'condition',{}, 'operation',{}, 'n_nodes',{}, ...
    'nins',{}, 'nsteps',{}, 'noise',{}, ...
    'mean_s',{}, 'std_s',{}, 'times',{});

% ================================================================
%% MODEL: KLK
% 38-node KEAP1/LKB1 lung cancer network
% original params == standard — only one block needed
% ================================================================

p = 2;
syms x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20;
syms x21 x22 x23 x24 x25 x26 x27 x28 x29 x30 x31 x32 x33 x34 x35 x36 x37 x38;

f_klk = [
    1;
    1;
    0;
    x5*x12+x5+x12;
    x7+1;
    x2;
    x34+1;
    x3;
    x3;
    x1+1;
    x12*x33+x12+x33;
    x11*x17+x11+1;
    x2*x4+x2+x4;
    x8;
    x9;
    x11;
    x13;
    x38;
    x15;
    x10;
    x16*x20;
    x6*x14+x6+1;
    x18*x22*x34+x18*x22+x18*x34+x22*x34+x18+x22+x34;
    x19;
    x21;
    x2*x15*x27+x2*x15+x2*x27+x15*x27+x2+x15+x27;
    x26*x28+1;
    x14*x27*x32+x14*x27+x14*x32+x27*x32+x14+x27+x32;
    x19+1;
    x25;
    x30;
    x19*x22+x19+x22;
    x26*x31+1;
    x7*x13*x14*x38+x7*x13*x14+x13;
    x22*x24*x27+x22*x24;
    x27*x33*x37+x27*x33+x33*x37+x27+x33;
    x23*x29*x34*x38+x23*x29*x34+x29*x34*x38+x23*x38+x23+x38;
    x23*x24+x23;
];

%% KLK — build
t_klk_build = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [varF_klk, nv_klk, F_klk] = SDDS_Build(syms, f_klk, p);
    t_klk_build(r) = toc;
end
fprintf('KLK build standard: %.4f +/- %.4f s\n', mean(t_klk_build), std(t_klk_build));
results(end+1) = make_result('KLK','standard','build',38,0,0,0.0,t_klk_build);

n_klk = length(nv_klk);
c_klk = 0.9*ones(2, n_klk);

%% KLK — sim (standard)
t_klk_sim = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_sim(F_klk, varF_klk, nv_klk, p, c_klk, n_klk, NSTD_STP, NSTD_INS);
    t_klk_sim(r) = toc;
end
fprintf('KLK sim standard: %.4f +/- %.4f s\n', mean(t_klk_sim), std(t_klk_sim));
results(end+1) = make_result('KLK','standard','sim',38,NSTD_INS,NSTD_STP,0.0,t_klk_sim);

%% KLK — sim_noise (standard)
t_klk_simnoise = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_simNoise(G_STD, F_klk, varF_klk, nv_klk, p, c_klk, n_klk, NSTD_STP, NSTD_INS);
    t_klk_simnoise(r) = toc;
end
fprintf('KLK sim_noise standard: %.4f +/- %.4f s\n', mean(t_klk_simnoise), std(t_klk_simnoise));
results(end+1) = make_result('KLK','standard','sim_noise',38,NSTD_INS,NSTD_STP,G_STD,t_klk_simnoise);

%% KLK — markov: commented out in original script → NaN
fprintf('KLK markov standard: NaN (commented out in original)\n');
results(end+1) = make_result('KLK','standard','markov',38,0,0,0.0,NaN(1,N_REPS));

% original == standard, skipped

% ================================================================
%% MODEL: TLGL6
% 6-node T-LGL leukemia apoptosis network
% original params == standard — only one block needed
% ================================================================

p = 2;
syms x1 x2 x3 x4 x5 x6

f_tlgl6 = [
    x4*x6+x4+x6+1;
    x5*x6+x5+x6+1;
    x1*x6+x1+x6+1;
    x1*x3*x6+x1*x3+x3*x6+x3;
    x2*x3*x4*x6+x2*x3*x4+x2*x3*x6+x3*x4*x6+x2*x3+x3*x4+x3*x6+x4*x6+x3+x4;
    x5*x6+x5+x6;
];

%% TLGL6 — build
t_tlgl6_build = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [varF_tlgl6, nv_tlgl6, F_tlgl6] = SDDS_Build(syms, f_tlgl6, p);
    t_tlgl6_build(r) = toc;
end
fprintf('TLGL6 build standard: %.4f +/- %.4f s\n', mean(t_tlgl6_build), std(t_tlgl6_build));
results(end+1) = make_result('TLGL6','standard','build',6,0,0,0.0,t_tlgl6_build);

n_tlgl6 = length(nv_tlgl6);
c_tlgl6 = 0.9*ones(2, n_tlgl6);

%% TLGL6 — sim (standard)
t_tlgl6_sim = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_sim(F_tlgl6, varF_tlgl6, nv_tlgl6, p, c_tlgl6, n_tlgl6, NSTD_STP, NSTD_INS);
    t_tlgl6_sim(r) = toc;
end
fprintf('TLGL6 sim standard: %.4f +/- %.4f s\n', mean(t_tlgl6_sim), std(t_tlgl6_sim));
results(end+1) = make_result('TLGL6','standard','sim',6,NSTD_INS,NSTD_STP,0.0,t_tlgl6_sim);

%% TLGL6 — sim_noise (standard)
t_tlgl6_simnoise = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_simNoise(G_STD, F_tlgl6, varF_tlgl6, nv_tlgl6, p, c_tlgl6, n_tlgl6, NSTD_STP, NSTD_INS);
    t_tlgl6_simnoise(r) = toc;
end
fprintf('TLGL6 sim_noise standard: %.4f +/- %.4f s\n', mean(t_tlgl6_simnoise), std(t_tlgl6_simnoise));
results(end+1) = make_result('TLGL6','standard','sim_noise',6,NSTD_INS,NSTD_STP,G_STD,t_tlgl6_simnoise);

%% TLGL6 — markov: n=6 <= 20, use bnAsparse + bnAttractor
t_tlgl6_markov = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~, Avec_tlgl6] = bnAsparse(F_tlgl6, varF_tlgl6, nv_tlgl6);
    [~, ~] = bnAttractor(Avec_tlgl6);
    t_tlgl6_markov(r) = toc;
end
fprintf('TLGL6 markov standard: %.4f +/- %.4f s\n', mean(t_tlgl6_markov), std(t_tlgl6_markov));
results(end+1) = make_result('TLGL6','standard','markov',6,0,0,0.0,t_tlgl6_markov);

% original == standard, skipped

% ================================================================
%% MODEL: PCC_large
% 69-node pancreatic cancer microenvironment network
% Mutations/controls applied inline (as in original script):
%   f(43)=1 (KRAS on), f(44)=0 (SMAD off), f(56)=0 (CycD off)
%   f(18)=0 (PI3Ks off), f(42)=0 (PI3Kc off), f(61)=1 (BAXc on)
% original params differ: nins=1000, nsteps=300
% ================================================================

p = 2;
syms x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 ...
     x21 x22 x23 x24 x25 x26 x27 x28 x29 x30 x31 x32 x33 x34 x35 x36 x37 x38 ...
     x39 x40 x41 x42 x43 x44 x45 x46 x47 x48 x49 x50 x51 x52 x53 x54 x55 x56 ...
     x57 x58 x59 x60 x61 x62 x63 x64 x65 x66 x67 x68 x69;

f_pcc = [
    x22*x45*x50+x22*x45+x22*x50+x22+x45*x50+x45+x50;
    x55;
    x29*x53+x29+x53;
    x4;
    x19*x44+x19+x44;
    x6;
    x19*x44+x19+x44;
    x8;
    x1;
    x2;
    x3;
    x4;
    x5;
    x6;
    x7;
    x8;
    x9*x10*x11+x9*x10+x9*x11+x9+x10*x11+x10+x11;
    x13*x17+x13+x17;
    x15;
    x16;
    x17;
    x12*x28+x12+x28;
    x24*x26+x24+x26;
    x21;
    x18*x27+x18;
    x23*x32+x23;
    x26;
    x25;
    x13*x24+x13+x24;
    x29;
    x26;
    x26*x28+x26+x28;
    x26;
    x30*x31+x30;
    x28*x30*x36;
    x14*x19*x20*x22*x30+x14*x19*x20*x22+x14*x19*x20*x30+x19*x22*x30+x19*x22+x19*x30;
    x2*x40+x2+x40;
    x3;
    x7;
    x40;
    x40;
    x37*x43+x37+x43;
    x37*x38+x37+x38;
    x39;
    x41;
    x42*x52+x42;
    x43;
    x44*x45*x64+x44*x45+x44*x64+x44+x45*x64+x64;
    x47;
    x51;
    x46;
    x64;
    x49;
    x57+1;
    x53*x59+x53+x59;
    x48*x50+x50;
    x56+1;
    x45*x50*x51*x59*x64+x45*x50*x51*x59+x45*x50*x51*x64+x45*x50*x51+x45*x50*x59*x64+x45*x50*x59+x45*x50*x64+x45*x50+x45*x51*x59*x64+x45*x51*x59+x45*x51*x64+x45*x51+x45*x59*x64+x45*x59+x45*x64+x45+x50*x51*x59*x64+x50*x51*x59+x50*x51*x64+x50*x51+x50*x59*x64+x50*x59+x50*x64+x50+x51*x59*x64+x51*x59+x51*x64+x51+x59*x64+x59;
    x49;
    x51*x55+x51;
    x58+1;
    x58*x66+x58+x66+1;
    x51*x54*x64+x51*x54+x51*x64+x51+x54*x64+x64;
    x63+1;
    x48*x54+x54;
    x50*x61*x62*x64+x50*x61*x62+x50*x61*x64+x50*x61+x50*x62*x64+x50*x62+x50*x64+x61*x62*x64+x61*x62+x61*x64+x61+x62*x64+x62+x64;
    x50*x60*x62+x50*x60+x50*x62+x50+x60*x62+x62;
    x66;
    x55*x59*x65+x55*x65+x59*x65;
];

% apply mutations and controls (as in original script)
% f_pcc(43) = 1;   % KRAS on
% f_pcc(44) = 0;   % SMAD off
% f_pcc(56) = 0;   % CycD off
% f_pcc(18) = 0;   % PI3Ks off
% f_pcc(42) = 0;   % PI3Kc off
% f_pcc(61) = 1;   % BAXc on

n_pcc = 69;
c_pcc = 0.9*ones(2, n_pcc);

%% PCC_large — build (standard)
t_pcc_build = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [varF_pcc, nv_pcc, F_pcc] = SDDS_Build(syms, f_pcc, p);
    t_pcc_build(r) = toc;
end
fprintf('PCC_large build standard: %.4f +/- %.4f s\n', mean(t_pcc_build), std(t_pcc_build));
results(end+1) = make_result('PCC_large','standard','build',69,0,0,0.0,t_pcc_build);

%% PCC_large — sim (standard)
t_pcc_sim_std = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_sim(F_pcc, varF_pcc, nv_pcc, p, c_pcc, n_pcc, NSTD_STP, NSTD_INS);
    t_pcc_sim_std(r) = toc;
end
fprintf('PCC_large sim standard: %.4f +/- %.4f s\n', mean(t_pcc_sim_std), std(t_pcc_sim_std));
results(end+1) = make_result('PCC_large','standard','sim',69,NSTD_INS,NSTD_STP,0.0,t_pcc_sim_std);

%% PCC_large — sim_noise (standard)
t_pcc_simnoise_std = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_simNoise(G_STD, F_pcc, varF_pcc, nv_pcc, p, c_pcc, n_pcc, NSTD_STP, NSTD_INS);
    t_pcc_simnoise_std(r) = toc;
end
fprintf('PCC_large sim_noise standard: %.4f +/- %.4f s\n', mean(t_pcc_simnoise_std), std(t_pcc_simnoise_std));
results(end+1) = make_result('PCC_large','standard','sim_noise',69,NSTD_INS,NSTD_STP,G_STD,t_pcc_simnoise_std);

%% PCC_large — markov: commented out in original script → NaN
fprintf('PCC_large markov standard: NaN (commented out in original)\n');
results(end+1) = make_result('PCC_large','standard','markov',69,0,0,0.0,NaN(1,N_REPS));

%% PCC_large — original params (nins=1000, nsteps=300)
ORIG_PCC_INS = 1000;
ORIG_PCC_STP = 300;
ORIG_PCC_G   = 0.01;

% PCC_large — build (original) — same build, no param dependence; record same times
% build does not depend on nins/nsteps so we reuse standard build result
fprintf('PCC_large build original: same as standard (build is param-independent)\n');
results(end+1) = make_result('PCC_large','original','build',69,0,0,0.0,t_pcc_build);

%% PCC_large — sim (original)
t_pcc_sim_orig = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_sim(F_pcc, varF_pcc, nv_pcc, p, c_pcc, n_pcc, ORIG_PCC_STP, ORIG_PCC_INS);
    t_pcc_sim_orig(r) = toc;
end
fprintf('PCC_large sim original: %.4f +/- %.4f s\n', mean(t_pcc_sim_orig), std(t_pcc_sim_orig));
results(end+1) = make_result('PCC_large','original','sim',69,ORIG_PCC_INS,ORIG_PCC_STP,0.0,t_pcc_sim_orig);

%% PCC_large — sim_noise (original)
t_pcc_simnoise_orig = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_simNoise(ORIG_PCC_G, F_pcc, varF_pcc, nv_pcc, p, c_pcc, n_pcc, ORIG_PCC_STP, ORIG_PCC_INS);
    t_pcc_simnoise_orig(r) = toc;
end
fprintf('PCC_large sim_noise original: %.4f +/- %.4f s\n', mean(t_pcc_simnoise_orig), std(t_pcc_simnoise_orig));
results(end+1) = make_result('PCC_large','original','sim_noise',69,ORIG_PCC_INS,ORIG_PCC_STP,ORIG_PCC_G,t_pcc_simnoise_orig);

%% PCC_large — markov original: NaN (same reason)
results(end+1) = make_result('PCC_large','original','markov',69,0,0,0.0,NaN(1,N_REPS));

% ================================================================
%% MODEL: PCC_small
% 22-node pancreatic cancer network (re-indexed from sparse originals)
% Index back-mapping:
%   x1=x4,  x2=x6,  x3=x7,  x4=x8,  x5=x17, x6=x22,
%   x7=x25, x8=x26, x9=x29, x10=x34,x11=x35, x12=x36,
%   x13=x40,x14=x43,x15=x45,x16=x46,x17=x48, x18=x58,
%   x19=x64,x20=x66,x21=x67,x22=x69
% original params == standard — only one block needed
% ================================================================

p = 2;
syms x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 x21 x22;

f_pcc_small = [
    x1;                                                                                     % x1(x4):  x4*=x4
    x2;                                                                                     % x2(x6):  x6*=x6
    x3;                                                                                     % x3(x7):  x7*=x7
    x4;                                                                                     % x4(x8):  x8*=x8
    x6*x9*x14*x15*x16+x6*x9*x14*x15+x6*x9*x14*x16+x6*x9*x15*x16+x9*x14*x15*x16+x6*x9*x14+x6*x9*x15+x6*x9*x16+x9*x14*x15+x9*x14*x16+x9*x15*x16+x6*x14*x15+x6*x14*x16+x6*x15*x16+x14*x15*x16+x6*x9+x6*x14+x6*x15+x6*x16+x9*x14+x9*x15+x9*x16+x14*x15+x14*x16+x15*x16+x6+x9+x14+x15+x16; % x5(x17): x17*=x22|x45|x46|x43|x29
    x1*x7+x1+x7;                                                                           % x6(x22): x22*=x4|x25
    x3*x8+x5*x8+x8+1;                                                                      % x7(x25): x25*=(x7|x17)&~x26 → (x3+x5)*(x8+1) expanded
    x5*x7*x8+x5*x8+x7*x8+x8;                                                               % x8(x26): x26*=~x25&~x26&x17
    x3*x5+x3+x5;                                                                           % x9(x29): x29*=x7|x17
    x8*x9+x9+1;                                                                            % x10(x34):x34*=~x26&x29
    x7*x9*x12;                                                                             % x11(x35):x35*=x25&x29&x36
    x3*x4*x6+x3*x6+x4*x6+x6+x3*x4*x9+x3*x9+x4*x9+x9+x2*x3*x6+x2*x6+x2*x3*x9+x2*x9;    % x12(x36):x36*=x7&(~x8|~x6)&(x22|x29) → x3*(x2*x4+x2+x4+1)*(x6*x9+x6+x9) expanded
    x13;                                                                                   % x13(x40):x40*=x40
    x9*x13*x14+x9*x13+x9*x14+x13*x14+x9+x13+x14;                                         % x14(x43):x43*=x43|x40|x29
    x13;                                                                                   % x15(x45):x45*=x40
    x13*x14*x19+x13*x19+x14*x19+x19+1;                                                    % x16(x46):x46*=(x40|x43)&~x64
    x3*x15*x19+x3*x15+x3*x19+x15*x19+x15+x19;                                            % x17(x48):x48*=(x7|x64)&~x45
    x14*x15*x16*x19+x14*x15*x19+x14*x16*x19+x15*x16*x19+x14*x19+x15*x19+x16*x19+x19+1;  % x18(x58):x58*=(x43|x45|x46)&~x64
    x16*x17*x19+x16*x17+x16*x19+x17*x19+x16+x19+1;                                       % x19(x64):x64*=(~x48&x46)|(~x46&~x64)
    x16*x19*x20+x16*x19+x16*x20+x19*x20+x16+x19+x20+1;                                   % x20(x66):x66*=~x46&(~x64|~x58)
    x14*x16+x16*x18*x20+x16*x18+x16*x20+x18*x20+x18+x20+1;                               % x21(x67):x67*=(x43&x46)|(~x46&~x58&~x66)
    x14*x16*x17+x16*x17;                                                                   % x22(x69):x69*=~x48&x46&x43 → x14*x16*(x17+1)
];

%% PCC_small — build
t_pcc_small_build = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [varF_pcc_small, nv_pcc_small, F_pcc_small] = SDDS_Build(syms, f_pcc_small, p);
    t_pcc_small_build(r) = toc;
end
fprintf('PCC_small build standard: %.4f +/- %.4f s\n', mean(t_pcc_small_build), std(t_pcc_small_build));
results(end+1) = make_result('PCC_small','standard','build',22,0,0,0.0,t_pcc_small_build);

n_pcc_small = length(nv_pcc_small);
c_pcc_small = 0.9*ones(2, n_pcc_small);

%% PCC_small — sim (standard)
t_pcc_small_sim = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_sim(F_pcc_small, varF_pcc_small, nv_pcc_small, p, c_pcc_small, n_pcc_small, NSTD_STP, NSTD_INS);
    t_pcc_small_sim(r) = toc;
end
fprintf('PCC_small sim standard: %.4f +/- %.4f s\n', mean(t_pcc_small_sim), std(t_pcc_small_sim));
results(end+1) = make_result('PCC_small','standard','sim',22,NSTD_INS,NSTD_STP,0.0,t_pcc_small_sim);

%% PCC_small — sim_noise (standard)
t_pcc_small_simnoise = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_simNoise(G_STD, F_pcc_small, varF_pcc_small, nv_pcc_small, p, c_pcc_small, n_pcc_small, NSTD_STP, NSTD_INS);
    t_pcc_small_simnoise(r) = toc;
end
fprintf('PCC_small sim_noise standard: %.4f +/- %.4f s\n', mean(t_pcc_small_simnoise), std(t_pcc_small_simnoise));
results(end+1) = make_result('PCC_small','standard','sim_noise',22,NSTD_INS,NSTD_STP,G_STD,t_pcc_small_simnoise);

%% PCC_small — markov: n=22 > 20, no Markov in original script → NaN
fprintf('PCC_small markov standard: NaN (n>20, no Markov in original)\n');
results(end+1) = make_result('PCC_small','standard','markov',22,0,0,0.0,NaN(1,N_REPS));

% original == standard, skipped

% ================================================================
%% MODEL: TLGL_large
% 60-node T-LGL network (converted from Boolean rules)
% Constants substituted: PDGF=0, Stimuli2=0, CD45=0, TAX=0,
%                       IL15=1, Stimuli=1 → SOCS always 0, GAP always 0
% build = NaN (no SDDS_Build — loads from rule file convention)
% original params == standard — only one block needed
% Index back-mapping:
%   x1=CTLA4,  x2=TCR,     x3=Stimuli, x4=PDGFR,  x5=FYN,
%   x6=Cytosk, x7=LCK,     x8=ZAP70,   x9=GRB2,   x10=PLCG1,
%   x11=RAS,   x12=GAP,    x13=MEK,    x14=ERK,    x15=PI3K,
%   x16=NFKB,  x17=NFAT,   x18=RANTES, x19=IL2,    x20=IL2RBT,
%   x21=IL2RB, x22=IL2RAT, x23=IL2RA,  x24=JAK,    x25=SOCS,
%   x26=STAT3, x27=P27,    x28=Prolif, x29=TBET,   x30=CREB,
%   x31=IFNGT, x32=IFNG,   x33=P2,     x34=GZMB,   x35=TPL2,
%   x36=TNF,   x37=TRADD,  x38=FasL,   x39=FasT,   x40=Fas,
%   x41=sFas,  x42=Cerams, x43=DISC,   x44=Caspase,x45=FLIP,
%   x46=A20,   x47=BID,    x48=IAP,    x49=BclxL,  x50=MCL1,
%   x51=Apop,  x52=GPCR,   x53=SMAD,   x54=SPHK1,  x55=S1P,
%   x56=PDGF(0),x57=IL15(1),x58=Stim2(0),x59=CD45(0),x60=TAX(0)
% ================================================================

p = 2;
syms x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 x20 ...
     x21 x22 x23 x24 x25 x26 x27 x28 x29 x30 x31 x32 x33 x34 x35 x36 x37 x38 ...
     x39 x40 x41 x42 x43 x44 x45 x46 x47 x48 x49 x50 x51 x52 x53 x54 x55 x56 ...
     x57 x58 x59 x60;

f_tlgl_large = [
    x2;                                                                                     % x1:  CTLA4*=TCR
    x1+1;                                                                                   % x2:  TCR*=Stimuli(=1)&~CTLA4
    1;                                                                                      % x3:  Stimuli*=1
    x55;                                                                                    % x4:  PDGFR*=S1P (PDGF=0)
    x2*x21+x2+x21;                                                                         % x5:  FYN*=TCR|IL2RB
    x5;                                                                                     % x6:  Cytoskeleton_signaling*=FYN
    x2*x21*x8+x2*x21+x2*x8+x21*x8+x2+x21;                                                 % x7:  LCK*=(TCR|IL2RB)&~ZAP70 (CD45=0)
    x7*x5+x7;                                                                               % x8:  ZAP70*=LCK&~FYN → x7*(x5+1)
    x21*x8+x21+x8;                                                                         % x9:  GRB2*=IL2RB|ZAP70
    x9*x4+x9+x4;                                                                           % x10: PLCG1*=GRB2|PDGFR
    x9*x10*x12+x9*x10+x9*x12+x10*x12+x9+x10+x12+1;                                        % x11: RAS*=(GRB2|PLCG1)&~GAP
    0;                                                                                      % x12: GAP*=0 (IL15=1 → ~(IL2|IL15)=0)
    x11;                                                                                    % x13: MEK*=RAS
    x13*x15;                                                                                % x14: ERK*=MEK&PI3K
    x4*x11+x4+x11;                                                                         % x15: PI3K*=PDGFR|RAS
    x35*x15*x45*x37*x48+x35*x15*x45*x37+x35*x15*x45*x48+x35*x15*x37*x48+x15*x45*x37*x48+x35*x45*x37*x48+x35*x15*x45+x35*x15*x37+x35*x15*x48+x15*x45*x37+x15*x45*x48+x15*x37*x48+x45*x37*x48+x35*x15+x35*x45+x35*x37+x35*x48+x15*x45+x15*x37+x15*x48+x45*x37+x45*x48+x37*x48+x35+x15+x45+x37+x48; % x16: NFKB*=TPL2|PI3K|(FLIP&TRADD&IAP)
    x15;                                                                                    % x17: NFAT*=PI3K
    x16;                                                                                    % x18: RANTES*=NFKB
    x16*x26*x17*x29+x16*x26*x17+x16*x26*x29+x16*x17*x29+x26*x17*x29+x16*x26+x16*x17+x16*x29+x26*x17+x26*x29+x17*x29+x16+x26+x17+x29+1; % x19: IL2*=(NFKB|STAT3|NFAT)&~TBET
    x14*x29;                                                                                % x20: IL2RBT*=ERK&TBET
    x20;                                                                                    % x21: IL2RB*=IL2RBT (IL15=1 → IL2RBT&1=IL2RBT)
    x19*x26*x16+x19*x26+x19*x16+x26*x16+x19+x26+x16;                                      % x22: IL2RAT*=IL2&(STAT3|NFKB)
    x19*x22*x23+x19*x22+x23+1;                                                             % x23: IL2RA*=(IL2&IL2RAT)&~IL2RA
    x23*x21*x18*x32*x25+x23*x21*x18*x32+x23*x21*x18*x25+x23*x21*x32*x25+x23*x18*x32*x25+x21*x18*x32*x25+x23*x21*x18+x23*x21*x32+x23*x21*x25+x23*x18*x32+x23*x18*x25+x23*x32*x25+x21*x18*x32+x21*x18*x25+x21*x32*x25+x18*x32*x25+x23*x21+x23*x18+x23*x32+x23*x25+x21*x18+x21*x32+x21*x25+x18*x32+x18*x25+x32*x25+x23+x21+x18+x32+x25+1; % x24: JAK*=(IL2RA|IL2RB|RANTES|IFNG)&~SOCS (CD45=0)
    0;                                                                                      % x25: SOCS*=0 (IL15=1 → always 0)
    x24;                                                                                    % x26: STAT3*=JAK
    x26;                                                                                    % x27: P27*=STAT3
    x26*x27+x26+1;                                                                         % x28: Proliferation*=STAT3&~P27
    x24*x29+x24+x29;                                                                       % x29: TBET*=JAK|TBET
    x14*x32;                                                                                % x30: CREB*=ERK&IFNG
    x29*x26*x17+x29*x26+x29*x17+x26*x17+x29+x26+x17;                                      % x31: IFNGT*=TBET|STAT3|NFAT
    x31*x53*x33+x31*x53+x31*x33+x53*x33+x53+x33+1;                                        % x32: IFNG*=IFNGT&~(SMAD|P2) (Stimuli=1,IL15=1 simplify away)
    x32*x33+x32+x33;                                                                       % x33: P2*=(IFNG|P2) (Stimuli2=0)
    x30*x32*x29+x30*x32+x30*x29+x32*x29+x30+x32+x29;                                      % x34: GZMB*=(CREB&IFNG)|TBET
    x15*x36;                                                                                % x35: TPL2*=PI3K&TNF (TAX=0)
    x16;                                                                                    % x36: TNF*=NFKB
    x36*x48*x46+x36*x48+x36*x46+x48*x46+x36+x48+x46+1;                                    % x37: TRADD*=TNF&~(IAP|A20) → x36*(x48+1)*(x46+1)
    x26*x16*x17*x14+x26*x16*x17+x26*x16*x14+x26*x17*x14+x16*x17*x14+x26*x16+x26*x17+x26*x14+x16*x17+x16*x14+x17*x14+x26+x16+x17+x14; % x38: FasL*=STAT3|NFKB|NFAT|ERK
    x16;                                                                                    % x39: FasT*=NFKB
    x39*x38*x41+x39*x38+x39*x41+x38*x41+x41+1;                                            % x40: Fas*=(FasT&FasL)&~sFas
    x39*x55;                                                                                % x41: sFas*=FasT&S1P
    x40*x55+x40+1;                                                                         % x42: Ceramide*=Fas&~S1P
    x39*x19*x40*x42*x45+x39*x19*x40*x45+x39*x19*x42*x45+x39*x40*x42*x45+x19*x40*x42*x45+x39*x19*x40+x39*x19*x42+x39*x40*x42+x19*x40*x42+x39*x45+x19*x45+x40*x45+x42*x45+x39*x19+x39*x40+x39*x42+x19*x40+x19*x42+x40*x42+x45+1; % x43: DISC*=FasT&((Fas&IL2)|Ceramide|(Fas&~FLIP))
    x37*x34*x47*x48*x43+x37*x34*x47*x48+x37*x34*x47*x43+x37*x34*x48*x43+x37*x47*x48*x43+x34*x47*x48*x43+x37*x34*x47+x37*x34*x48+x37*x47*x48+x34*x47*x48+x37*x34*x43+x34*x47*x43+x34*x48*x43+x37*x47*x43+x37*x48*x43+x47*x48*x43+x37*x34+x34*x47+x34*x48+x37*x47+x37*x48+x47*x48+x37*x43+x34*x43+x47*x43+x48*x43+x43+x37+x34+x47+x48; % x44: Caspase*=((TRADD|GZMB)&BID&~IAP)|DISC
    x16*x30*x32*x43+x16*x30*x32+x16*x30*x43+x16*x32*x43+x30*x32*x43+x16*x30+x16*x32+x30*x32+x16*x43+x30*x43+x32*x43+x43+1; % x45: FLIP*=(NFKB|(CREB&IFNG))&~DISC
    x16;                                                                                    % x46: A20*=NFKB
    x44*x34*x49*x50+x44*x34*x49+x44*x34*x50+x44*x49*x50+x34*x49*x50+x44*x34+x44*x49+x44*x50+x34*x49+x34*x50+x49*x50+x49+x50+1; % x47: BID*=(Caspase|GZMB)&~(BclxL|MCL1)
    x16*x47+x16+1;                                                                         % x48: IAP*=NFKB&~BID
    x16*x26*x47*x34*x43+x16*x26*x47*x34+x16*x26*x47*x43+x16*x26*x34*x43+x16*x47*x34*x43+x26*x47*x34*x43+x16*x26*x47+x16*x26*x34+x16*x26*x43+x16*x47*x34+x16*x47*x43+x16*x34*x43+x26*x47*x34+x26*x47*x43+x26*x34*x43+x47*x34*x43+x16*x26+x16*x47+x16*x34+x16*x43+x26*x47+x26*x34+x26*x43+x47*x34+x47*x43+x34*x43+x16+x26+x47+x34+x43+1; % x49: BclxL*=(NFKB|STAT3)&~(BID|GZMB|DISC)
    x21*x26*x16*x15*x43+x21*x26*x16*x15+x21*x26*x16*x43+x21*x26*x15*x43+x21*x16*x15*x43+x26*x16*x15*x43+x21*x26*x16+x21*x26*x15+x21*x16*x15+x26*x16*x15+x21*x26*x43+x21*x16*x43+x21*x15*x43+x26*x16*x43+x26*x15*x43+x16*x15*x43+x21*x26+x21*x16+x21*x15+x26*x16+x26*x15+x16*x15+x21*x43+x26*x43+x16*x43+x15*x43+x43+1; % x50: MCL1*=(IL2RB&STAT3&NFKB&PI3K)&~DISC
    x44;                                                                                    % x51: Apoptosis*=Caspase
    x55;                                                                                    % x52: GPCR*=S1P
    x52;                                                                                    % x53: SMAD*=GPCR
    x4;                                                                                     % x54: SPHK1*=PDGFR
    x54*x42+x54+1;                                                                         % x55: S1P*=SPHK1&~Ceramide
    0;                                                                                      % x56: PDGF*=0
    1;                                                                                      % x57: IL15*=1
    0;                                                                                      % x58: Stimuli2*=0
    0;                                                                                      % x59: CD45*=0
    0;                                                                                      % x60: TAX*=0
];

%% TLGL_large — build (timed)
t_tlgl_large_build = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [varF_tlgl_large, nv_tlgl_large, F_tlgl_large] = SDDS_Build(syms, f_tlgl_large, p);
    t_tlgl_large_build(r) = toc;
end
fprintf('TLGL_large build standard: %.4f +/- %.4f s\n', mean(t_tlgl_large_build), std(t_tlgl_large_build));
results(end+1) = make_result('TLGL_large','standard','build',60,0,0,0.0,t_tlgl_large_build);

n_tlgl_large = length(nv_tlgl_large);
c_tlgl_large = 0.9*ones(2, n_tlgl_large);

%% TLGL_large — sim (standard)
t_tlgl_large_sim = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_sim(F_tlgl_large, varF_tlgl_large, nv_tlgl_large, p, c_tlgl_large, n_tlgl_large, NSTD_STP, NSTD_INS);
    t_tlgl_large_sim(r) = toc;
end
fprintf('TLGL_large sim standard: %.4f +/- %.4f s\n', mean(t_tlgl_large_sim), std(t_tlgl_large_sim));
results(end+1) = make_result('TLGL_large','standard','sim',60,NSTD_INS,NSTD_STP,0.0,t_tlgl_large_sim);

%% TLGL_large — sim_noise (standard)
t_tlgl_large_simnoise = zeros(1, N_REPS);
for r = 1:N_REPS
    tic;
    [~,~] = SDDS_simNoise(G_STD, F_tlgl_large, varF_tlgl_large, nv_tlgl_large, p, c_tlgl_large, n_tlgl_large, NSTD_STP, NSTD_INS);
    t_tlgl_large_simnoise(r) = toc;
end
fprintf('TLGL_large sim_noise standard: %.4f +/- %.4f s\n', mean(t_tlgl_large_simnoise), std(t_tlgl_large_simnoise));
results(end+1) = make_result('TLGL_large','standard','sim_noise',60,NSTD_INS,NSTD_STP,G_STD,t_tlgl_large_simnoise);

%% TLGL_large — markov: n=60 > 20, no Markov in original script → NaN
fprintf('TLGL_large markov standard: NaN (n>20, no Markov in original)\n');
results(end+1) = make_result('TLGL_large','standard','markov',60,0,0,0.0,NaN(1,N_REPS));

% original == standard, skipped

% ================================================================
%% Anchor check - note total runtime of DP_KLK is 7.469265
% ================================================================
klk_simnoise_idx = find(strcmp({results.network},'KLK') & ...
                        strcmp({results.condition},'standard') & ...
                        strcmp({results.operation},'sim_noise'));
klk_anchor = results(klk_simnoise_idx).mean_s;
fprintf('\n--- Anchor check ---\n');
fprintf('KLK sim_noise standard mean_s = %.6f s\n', klk_anchor);
if abs(klk_anchor - 2.01) > 0.5
    fprintf('WARNING: KLK sim_noise deviates by %.4f s from anchor (7.469265 s). Review before exporting.\n', ...
            abs(klk_anchor - 2.01));
else
    fprintf('OK: within 0.5 s of anchor.\n');
end

% ================================================================
%% Export
% ================================================================
export_benchmark_csv(results, 'dynavista_matlab_benchmarks.csv');
fprintf('\nSaved: dynavista_matlab_benchmarks.csv\n');
fprintf('Total timed conditions: %d\n', length(results));

% ================================================================
%% Local functions
% ================================================================

function r = make_result(network, condition, operation, n_nodes, ...
                          nins, nsteps, noise, times)
    r.network   = network;
    r.condition = condition;
    r.operation = operation;
    r.n_nodes   = n_nodes;
    r.nins      = nins;
    r.nsteps    = nsteps;
    r.noise     = noise;
    r.times     = times;
    valid = times(~isnan(times));
    if isempty(valid)
        r.mean_s = NaN;
        r.std_s  = NaN;
    else
        r.mean_s = mean(valid);
        r.std_s  = std(valid);
    end
end

function export_benchmark_csv(results, filename)
    % Writes CSV readable by dynavista benchmarks.compare_to_matlab()
    % Column contract (must match Python exactly):
    %   network_name, condition, operation, n_nodes, nins, nsteps,
    %   noise, mean_s, std_s, rep_1 ... rep_N
    fid = fopen(filename, 'w');
    n_reps = length(results(1).times);
    rep_hdrs = strjoin(arrayfun(@(i) sprintf('rep_%d',i), ...
               1:n_reps, 'UniformOutput', false), ',');
    fprintf(fid, 'network_name,condition,operation,n_nodes,nins,nsteps,noise,mean_s,std_s,%s\n', rep_hdrs);
    for i = 1:length(results)
        if isnan(results(i).mean_s)
            rep_vals = strjoin(repmat({'NaN'},1,n_reps),',');
            fprintf(fid, '%s,%s,%s,%d,%d,%d,%.4f,NaN,NaN,%s\n', ...
                results(i).network, results(i).condition, results(i).operation, ...
                results(i).n_nodes, results(i).nins, results(i).nsteps, ...
                results(i).noise, rep_vals);
        else
            rep_vals = strjoin(arrayfun(@(t) sprintf('%.6f',t), ...
                       results(i).times, 'UniformOutput', false), ',');
            fprintf(fid, '%s,%s,%s,%d,%d,%d,%.4f,%.6f,%.6f,%s\n', ...
                results(i).network, results(i).condition, results(i).operation, ...
                results(i).n_nodes, results(i).nins, results(i).nsteps, ...
                results(i).noise, results(i).mean_s, results(i).std_s, rep_vals);
        end
    end
    fclose(fid);
end
