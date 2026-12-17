% RUN_STEADY_SCENARIOS_BF.M
% Standalone MATLAB/Simulink R2024b runner reproducing all 9 constant-current
% benchmark scenarios (Groups A, B, and E) on the pre-built two-node Panasonic
% NCR18650BF model (HGR_Benchmark_BF.slx) with Serik et al. (2024) entropy data.
%
% Requirements: MATLAB R2024b+, Simulink, Simscape, Simscape Battery.
% Usage: Open MATLAB in the `matlab/` folder and run `run_steady_scenarios_BF`.

clear; clc;
warning('off', 'all');

mat_dir = fileparts(mfilename('fullpath'));
out_dir = fullfile(fileparts(mat_dir), 'sim_csv');
addpath(mat_dir);
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

% Load Panasonic NCR18650BF lookup tables and Serik et al. (2024) entropy profile
load(fullfile(mat_dir, 'lookup_tables_BF.mat'));

mdl = 'HGR_Benchmark_BF';
slx = fullfile(mat_dir, [mdl '.slx']);
if bdIsLoaded(mdl), close_system(mdl, 0); end
load_system(slx);

% 9 Steady-State Scenarios: {ID, I_cmd(A), T_amb(C), T_init(C), h(W/m2K), SOC0, output_csv}
scenarios = {
    'A1', -0.5*AH_bf, 25.00, 25.00, 10.0, 1.0000, 'sim_A1_05C_25C_BF.csv';
    'A2', -1.0*AH_bf, 25.00, 25.00, 10.0, 1.0000, 'sim_A2_1C_25C_BF.csv';
    'A3', -2.0*AH_bf, 25.00, 25.00, 10.0, 1.0000, 'sim_A3_2C_25C_BF.csv';
    'B1', -1.0*AH_bf, 10.00, 25.00, 10.0, 1.0000, 'sim_B1_1C_10C_BF.csv';
    'B2', -1.0*AH_bf, 40.00, 25.00, 10.0, 1.0000, 'sim_B2_1C_40C_BF.csv';
    'B3', -1.0*AH_bf, 60.00, 25.00, 10.0, 1.0000, 'sim_B3_1C_60C_BF.csv';
    'E1', -1.0*AH_bf, 10.00, 10.00, 10.0, 1.0000, 'sim_E1_1C_10C_eq_BF.csv';
    'E2', -1.0*AH_bf, 40.00, 40.00, 10.0, 1.0000, 'sim_E2_1C_40C_eq_BF.csv';
    'E3', -1.0*AH_bf, 60.00, 60.00, 10.0, 1.0000, 'sim_E3_1C_60C_eq_BF.csv';
};

fprintf('==================================================================================================\n');
fprintf('PANASONIC NCR18650BF BENCHMARK (Groups A, B, E) — AH = %.3f Ah, m*cp = %.2f J/K\n', AH_bf, mcp_bf);
fprintf('==================================================================================================\n');
fprintf('%-6s | %6s | %5s | %6s | %6s | %7s | %6s | %6s | %7s | %7s\n', ...
    'ID', 'I(A)', 'Ta(C)', 'TcMax', 'TsMax', 'QRef_W', 'BS_%', 'Cal_%', 'ECMir%', 'ECMto%');
fprintf('--------------------------------------------------------------------------------------------------\n');

for s = 1:size(scenarios, 1)
    sc_id        = scenarios{s, 1};
    I_cmd_val    = scenarios{s, 2};
    T_amb_C_val  = scenarios{s, 3};
    T_init_C_val = scenarios{s, 4};
    h_conv_val   = scenarios{s, 5};
    SOC_init_val = scenarios{s, 6};
    csv_name     = scenarios{s, 7};

    T_amb_K_val  = T_amb_C_val + 273.15;
    T_init_K_val = T_init_C_val + 273.15;

    out = sim(mdl);
    csv_path = fullfile(out_dir, csv_name);
    export_simulink_csv(out, csv_path);

    T = readtable(csv_path);
    T = T(T.Time_s >= 1, :);
    qref = T.HGR_Ref_W;
    qirr = T.Qirr_Ref_W;
    mref = mean(abs(qref));
    mirr = mean(abs(qirr));

    n_bs    = sqrt(mean((T.HGR_BS_W  - qref).^2)) / mref * 100;
    n_cal   = sqrt(mean((T.HGR_Cal_W - qref).^2)) / mref * 100;
    n_ecmir = sqrt(mean((T.HGR_ECM_W - qirr).^2)) / mirr * 100;
    n_ecmto = sqrt(mean((T.HGR_ECM_W - qref).^2)) / mref * 100;

    fprintf('%-6s | %6.3f | %5.1f | %6.2f | %6.2f | %7.4f | %5.2f%% | %5.2f%% | %6.2f%% | %6.2f%%\n', ...
        sc_id, abs(I_cmd_val), T_amb_C_val, max(T.T_Cell_C), max(T.T_Surf_C), mref, ...
        n_bs, n_cal, n_ecmir, n_ecmto);
end
fprintf('==================================================================================================\n');
close_system(mdl, 0);
fprintf('Done! All steady-state CSV outputs saved to: %s\n', out_dir);
