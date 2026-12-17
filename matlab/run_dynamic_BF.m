% RUN_DYNAMIC_BF.M
% Membangun klon HGR_Benchmark_BF_Dyn.slx dari HGR_Benchmark_BF.slx untuk menguji
% kinerja estimator HGR (HGR_Ref, HGR_B, HGR_BS, HGR_Cal, HGR_ECM) pada profil
% arus dinamis multi-level (step-pulse):
%   D1: Dynamic Multi-Step Pulse (0 / 1.0 / 1.5 / 3.5 A, siklus 180 s, 25 C) — kompatibel dummy load 3.5 A
%   D2: High-Rate EV Dynamic Pulse (0 / 2.0 / 3.0 / 6.0 A, siklus 180 s, 25 C) — transien agresif hingga 2C
% Menyimpan hasil ke DATA PENGUJIAN BF/sim_D1_Dynamic_BF.csv & sim_D2_Dynamic_BF.csv.

clear; clc;
warning('off', 'all');

out_dir  = fileparts(mfilename('fullpath'));
root_dir = fileparts(out_dir);
addpath(root_dir);

% Muat lookup_tables_BF.mat ke base workspace
load(fullfile(out_dir, 'lookup_tables_BF.mat'));

% Variabel dasar
T_amb_C_val  = 25.0;
T_amb_K_val  = 298.15;
T_init_K_val = 298.15;
h_conv_val   = 10.0;
SOC_init_val = 1.0;

% Siapkan model klon dinamis
src_slx = fullfile(out_dir, 'HGR_Benchmark_BF.slx');
dyn_mdl = 'HGR_Benchmark_BF_Dyn';
dyn_slx = fullfile(out_dir, [dyn_mdl '.slx']);

if bdIsLoaded(dyn_mdl), close_system(dyn_mdl, 0); end
copyfile(src_slx, dyn_slx, 'f');
load_system(dyn_slx);

% Ganti blok Constant arus dengan From Workspace ('I_dyn_ts')
const_blk = [dyn_mdl '/Constant'];
pos = get_param(const_blk, 'Position');
orient = get_param(const_blk, 'Orientation');

% Cari koneksi keluar dari blok Constant
ph = get_param(const_blk, 'PortHandles');
line_h = get_param(ph.Outport(1), 'Line');
dst_ports = get_param(line_h, 'DstPortHandle');

delete_line(line_h);
delete_block(const_blk);

fw_blk = [dyn_mdl '/Dynamic_Current'];
add_block('simulink/Sources/From Workspace', fw_blk, ...
    'Position', pos, ...
    'Orientation', orient, ...
    'VariableName', 'I_dyn_ts', ...
    'Interpolate', 'off', ...
    'OutputAfterFinalValue', 'Holding final value');

fw_ph = get_param(fw_blk, 'PortHandles');
for k = 1:numel(dst_ports)
    add_line(dyn_mdl, fw_ph.Outport(1), dst_ports(k), 'autorouting', 'on');
end

% Pastikan MaxStep = 0.5 s agar transien step pulsa diselesaikan secara presisi
set_param(dyn_mdl, 'MaxStep', '0.5', 'StopTime', '10000');
save_system(dyn_mdl, dyn_slx);
fprintf('Model dinamis %s berhasil dibangun.\n\n', dyn_slx);

% Fungsi pembuat profil siklus 180 s
t_grid = (0:1:9000)';
t_mod  = mod(t_grid, 180);

% Profil D1: 0 / 1.0 / 1.5 / 3.5 A (negatif = discharge)
I_D1 = zeros(size(t_grid));
I_D1(t_mod >= 0   & t_mod < 30)  = -1.5;
I_D1(t_mod >= 30  & t_mod < 75)  = -3.5;
I_D1(t_mod >= 75  & t_mod < 105) =  0.0;
I_D1(t_mod >= 105 & t_mod < 135) = -3.5;
I_D1(t_mod >= 135 & t_mod < 160) = -1.0;
I_D1(t_mod >= 160 & t_mod < 180) =  0.0;

% Profil D2: 0 / 2.0 / 3.0 / 6.0 A (hingga 2C EV pulse)
I_D2 = zeros(size(t_grid));
I_D2(t_mod >= 0   & t_mod < 30)  = -3.0;
I_D2(t_mod >= 30  & t_mod < 75)  = -6.0;
I_D2(t_mod >= 75  & t_mod < 105) =  0.0;
I_D2(t_mod >= 105 & t_mod < 135) = -6.0;
I_D2(t_mod >= 135 & t_mod < 160) = -2.0;
I_D2(t_mod >= 160 & t_mod < 180) =  0.0;

dyn_cases = {
    'D1_Pulse_3p5A', I_D1, 'sim_D1_Dynamic_BF.csv';
    'D2_Pulse_6p0A', I_D2, 'sim_D2_Dynamic_BF.csv'
};

fprintf('===================================================================================================================\n');
fprintf('HASIL SIMULASI PROFIL ARUS DINAMIS — PANASONIC NCR18650BF (Simulink R2024b, 25 C, h=10 W/m2K)\n');
fprintf('===================================================================================================================\n');
fprintf('%-15s | %6s | %6s | %6s | %7s | %7s | %7s | %7s | %7s | %7s\n', ...
    'Skenario', 'Dur(s)', 'TcMax', 'dTMax', 'QRef_W', 'BS_%', 'Cal_%', 'Cal_W', 'ECMir%', 'ECMto%');
fprintf('-------------------------------------------------------------------------------------------------------------------\n');

for c = 1:size(dyn_cases, 1)
    cid = dyn_cases{c, 1};
    I_vec = dyn_cases{c, 2};
    csv_name = dyn_cases{c, 3};

    I_dyn_ts = timeseries(I_vec, t_grid);
    assignin('base', 'I_dyn_ts', I_dyn_ts);

    out = sim(dyn_mdl);
    csv_path = fullfile(out_dir, csv_name);
    export_simulink_csv(out, csv_path);

    T = readtable(csv_path);
    T = T(T.Time_s >= 1, :);
    qref = T.HGR_Ref_W;
    qirr = T.Qirr_Ref_W;
    mref = mean(qref);
    mirr = mean(qirr);

    n_bs    = sqrt(mean((T.HGR_BS_W  - qref).^2)) / mref * 100;
    rmse_cal = sqrt(mean((T.HGR_Cal_W - qref).^2));
    n_cal   = rmse_cal / mref * 100;
    n_ecmir = sqrt(mean((T.HGR_ECM_W - qirr).^2)) / mirr * 100;
    n_ecmto = sqrt(mean((T.HGR_ECM_W - qref).^2)) / mref * 100;

    fprintf('%-15s | %6.0f | %6.2f | %6.2f | %7.4f | %6.2f%% | %6.2f%% | %7.4f | %6.2f%% | %6.2f%%\n', ...
        cid, max(T.Time_s), max(T.T_Cell_C), max(T.T_Cell_C - T.T_Surf_C), mref, ...
        n_bs, n_cal, rmse_cal, n_ecmir, n_ecmto);
end
fprintf('===================================================================================================================\n');

close_system(dyn_mdl, 0);
fprintf('\nSimulasi profil dinamis selesai!\n');
