function export_simulink_csv(out, nama_file)
% EKSPOR_CSV Mengekspor hasil simulasi (SimulationOutput 'out') ke file CSV 18 kolom
% sesuai Bagian 5 Instruksi_Perbaikan_Simulasi_HGR.docx.

    cols = { ...
        'Time_s', ...
        'I_A', ...
        'V_bat_V', ...
        'OCV_V', ...
        'SOC', ...
        'T_Cell_C', ...
        'T_Surf_C', ...
        'T_Amb_C', ...
        'dUdT_VperK', ...
        'R0_used_Ohm', ...
        'Req_ECM_Ohm', ...
        'Qirr_Ref_W', ...
        'Qrev_Ref_W', ...
        'HGR_Ref_W', ...
        'HGR_B_W', ...
        'HGR_BS_W', ...
        'HGR_Cal_W', ...
        'HGR_ECM_W' ...
    };

    t = get_var(out, 'Time_s');
    N = numel(t);

    % Jika baris terakhir terduplikasi akibat Stop block di tengah step, ambil hanya waktu unik (dt = 1 s)
    [t_uniq, idx_uniq] = unique(t, 'stable');
    % Pastikan hanya mengambil titik waktu integer 0, 1, 2, ... (selisih tepat 1 s)
    valid_mask = abs(t_uniq - round(t_uniq)) < 1e-9;
    if all(diff(t_uniq(valid_mask)) == 1)
        idx_keep = idx_uniq(valid_mask);
    else
        idx_keep = idx_uniq;
    end

    N_keep = numel(idx_keep);
    data_mat = zeros(N_keep, numel(cols));

    for c = 1:numel(cols)
        v = get_var(out, cols{c});
        if isscalar(v)
            v_col = repmat(v, N_keep, 1);
        else
            v = v(:);
            v_col = v(idx_keep);
        end
        data_mat(:, c) = v_col;
    end

    % Tulis ke file CSV tanpa pembulatan (presisi penuh %.15g)
    fid = fopen(nama_file, 'w');
    if fid == -1
        error('Gagal membuka file %s untuk ditulis.', nama_file);
    end
    fprintf(fid, '%s\n', strjoin(cols, ','));
    fmt = [repmat('%.15g,', 1, numel(cols)-1), '%.15g\n'];
    for r = 1:N_keep
        fprintf(fid, fmt, data_mat(r, :));
    end
    fclose(fid);
end

function v = get_var(out, name)
    if isa(out, 'Simulink.SimulationOutput')
        if isprop(out, name) || ismember(name, out.who)
            raw = out.get(name);
        else
            error('Variabel %s tidak ditemukan di SimulationOutput out.', name);
        end
    elseif isstruct(out) && isfield(out, name)
        raw = out.(name);
    else
        error('Input out tidak valid atau variabel %s tidak ada.', name);
    end

    if isa(raw, 'timeseries')
        v = squeeze(raw.Data);
    elseif isstruct(raw) && isfield(raw, 'signals')
        v = squeeze(raw.signals.values);
    else
        v = squeeze(raw);
    end
end
