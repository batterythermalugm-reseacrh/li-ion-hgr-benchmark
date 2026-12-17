% RUN_EXP_VAL_05C_1C_BF.M
% Menjalankan 4 simulasi validasi Simulink R2024b (Panasonic NCR18650BF resmi, tanpa fudging!)
% yang dipasangkan persis dengan kondisi eksperimen baru 3 Desember 2026 (0.5C & 1.0C, 0 dropout):
%   1) EXP05_h48 : I = 1.5447 A, Tamb = 26.20 C, T0 = 27.47 C, SOC0 = 0.9994, h = 4.79 W/m2K (cooldown-cal)
%   2) EXP05_h10 : I = 1.5447 A, Tamb = 26.20 C, T0 = 27.47 C, SOC0 = 0.9994, h = 10.0 W/m2K (baseline)
%   3) EXP10_h56 : I = 3.0984 A, Tamb = 26.61 C, T0 = 26.84 C, SOC0 = 0.9986, h = 5.58 W/m2K (cooldown-cal)
%   4) EXP10_h10 : I = 3.0984 A, Tamb = 26.61 C, T0 = 26.84 C, SOC0 = 0.9986, h = 10.0 W/m2K (baseline)

clear; clc;
warning('off', 'all');

out_dir  = fileparts(mfilename('fullpath'));
root_dir = fileparts(out_dir);
addpath(root_dir);

load(fullfile(out_dir, 'lookup_tables_BF.mat'));

mdl = 'HGR_Benchmark_BF';
slx = fullfile(out_dir, [mdl '.slx']);
if bdIsLoaded(mdl), close_system(mdl, 0); end
load_system(slx);

cases = {
    'EXP05_h48', -1.5447, 26.20, 27.47,  4.79, 0.9994, 'sim_EXP05_BF_h48.csv';
    'EXP05_h10', -1.5447, 26.20, 27.47, 10.00, 0.9994, 'sim_EXP05_BF_h10.csv';
    'EXP10_h56', -3.0984, 26.61, 26.84,  5.58, 0.9986, 'sim_EXP10_BF_h56.csv';
    'EXP10_h10', -3.0984, 26.61, 26.84, 10.00, 0.9986, 'sim_EXP10_BF_h10.csv';
};

fprintf('======================================================================================================\n');
fprintf('SIMULASI VALIDASI MULTI-C-RATE (0.5C & 1.0C) — SIMULINK R2024b PANASONIC NCR18650BF\n');
fprintf('======================================================================================================\n');
fprintf('%-10s | %6s | %5s | %6s | %6s | %7s | %6s | %6s | %7s | %7s\n', ...
    'Case', 'I(A)', 'h', 'Dur(s)', 'TsMax', 'QRef_W', 'BS_%', 'Cal_%', 'ECMir%', 'ECMto%');
fprintf('------------------------------------------------------------------------------------------------------\n');

for k = 1:size(cases, 1)
    cid          = cases{k, 1};
    I_cmd_val    = cases{k, 2};
    T_amb_C_val  = cases{k, 3};
    T_init_C_val = cases{k, 4};
    h_conv_val   = cases{k, 5};
    SOC_init_val = cases{k, 6};
    csv_name     = cases{k, 7};

    T_amb_K_val  = T_amb_C_val + 273.15;
    T_init_K_val = T_init_C_val + 273.15;

    out = sim(mdl);
    csv_path = fullfile(out_dir, csv_name);
    export_simulink_csv(out, csv_path);

    T = readtable(csv_path);
    T = T(T.Time_s >= 1, :);
    qref = T.HGR_Ref_W;
    qirr = T.Qirr_Ref_W;
    n_bs   = sqrt(mean((T.HGR_BS_W  - qref).^2)) / mean(qref) * 100;
    n_cal  = sqrt(mean((T.HGR_Cal_W - qref).^2)) / mean(qref) * 100;
    n_ecmi = sqrt(mean((T.HGR_ECM_W - qirr).^2)) / mean(qirr) * 100;
    n_ecmt = sqrt(mean((T.HGR_ECM_W - qref).^2)) / mean(qref) * 100;

    fprintf('%-10s | %6.4f | %5.2f | %6.0f | %6.2f | %7.4f | %5.2f%% | %5.2f%% | %6.2f%% | %6.2f%%\n', ...
        cid, abs(I_cmd_val), h_conv_val, max(T.Time_s), max(T.T_Surf_C), mean(qref), ...
        n_bs, n_cal, n_ecmi, n_ecmt);
end
fprintf('======================================================================================================\n');

close_system(mdl, 0);
fprintf('Selesai menjalankan 4 simulasi validasi 0.5C & 1.0C!\n');
