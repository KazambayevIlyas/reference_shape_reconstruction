function reference_shape_reconstruction(input_file, output_folder, make_animation, use_mad)
%REFERENCE_SHAPE_RECONSTRUCTION  Reference-shape reconstruction of open-channel velocity
%   from four Doppler flowmeters and GMCM-1 surveys.
%
%   reference_shape_reconstruction                      % uses original_water_dataset.csv next to this file
%   reference_shape_reconstruction(csv_file, out_dir)
%   reference_shape_reconstruction(csv_file, out_dir, false)   % without the 3D animation
%
%   One data source, one set of parameters, every number and figure of the
%   revised manuscript is produced here:
%     1. Data audit and cleaning (stages S1a, S1b, S2, S3, S4), removal counts
%     2. Synchronisation check by pairwise cross-correlation
%     3. Reference transverse shape from the 7 April 2025 GMCM-1 survey
%     4. Reconstruction and independent validation against the
%        12 June 2025 GMCM-1 survey (no scaling factors)
%     5. Two-fold spatial-sampling analysis and screening uncertainty budget
%     6. Sensitivity analysis (reference profile, positions, time window)
%     7. Figures (Palatino Linotype, 16 pt, units on every axis) and tables
%     8. 3D animation of the reconstructed field, 7 Apr - 12 Jun 2025
%        (visualisation only; MP4, VideoWriter)
%
%   A Python version with identical numbers: reference_shape_reconstruction.py
%
%   Requires MATLAB R2020b or newer, no toolboxes.
%   Outputs: <out_dir>/figures/*.png (600 dpi) and *.pdf (vector), one file per panel,
%            <out_dir>/tables/*.csv, <out_dir>/summary.txt

%% ============================== SETTINGS ===============================
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
if nargin < 1 || isempty(input_file)
    input_file = fullfile(here, 'original_water_dataset.csv');
    if ~isfile(input_file)                                  % repository layout: ../data/
        input_file = fullfile(fileparts(here), 'data', 'original_water_dataset.csv');
    end
end
if nargin < 2 || isempty(output_folder), output_folder = fullfile(here, 'Results_revision'); end
if nargin < 3 || isempty(make_animation), make_animation = true; end
if nargin < 4 || isempty(use_mad), use_mad = true; end
fig_dir = fullfile(output_folder, 'figures');
tab_dir = fullfile(output_folder, 'tables');
% Start from empty output folders so that files from earlier runs cannot be mixed in
if isfolder(fig_dir), rmdir(fig_dir, 's'); end
if isfolder(tab_dir), rmdir(tab_dir, 's'); end
mkdir(fig_dir); mkdir(tab_dir);

P = struct();
% --- Instrument range (Table 1, POTOK-100F) ---
P.v_min = 0.02;  P.v_max = 2.0;          % m/s
P.h_min = 0;     P.h_max = 5000;         % mm
% --- Moving-median MAD filter (Equation 2) ---
P.mad_window = 25;                       % samples (25 x 10 min = 250 min)
P.mad_k      = 3;                        % threshold, multiples of 1.4826*MAD
% --- Database field-mapping error (D4 velocity <-> flow swapped) ---
P.swap_threshold = 10;                   % m/s, values above are discharge, not velocity
% --- Cross-correlation check ---
P.max_lag = 12;                          % samples (+/- 2 h)
P.sync_start = datetime(2025,4,3);
P.sync_end   = datetime(2025,6,12,11,50,0);
% --- Channel geometry (Figure 3) ---
P.B   = 47.6;                                    % bottom width, m
P.y_s = [5.95 17.85 29.75 41.65];                % sensor centre lines from left toe, m
P.y_v = ((1:8) - 0.5) / 8 * P.B;                 % 8 GMCM-1 verticals at strip centres, m
% --- Survey dates and validation window ---
P.cal_date = datetime(2025,4,7);
P.val_date = datetime(2025,6,12);
P.val_win  = [datetime(2025,6,12,0,0,0), datetime(2025,6,12,11,50,0)];   % main window
% --- Figure style ---
P.font = 'Palatino Linotype';
P.fs   = 16;
P.col  = [0.106 0.392 0.745;   % D1  dark blue
          0.851 0.325 0.118;   % D2  dark orange
          0.000 0.541 0.431;   % D3  dark teal
          0.600 0.420 0.000];  % D4  dark ochre
P.c_before = [0.106 0.392 0.745];
P.c_after  = [0.851 0.325 0.118];
P.grey     = [0.35 0.35 0.35];
P.dimless  = ['(' char(8211) ')'];   % marks dimensionless / categorical axes

apply_style(P);

%% ============================ REFERENCE DATA ===========================
% Table 2: GMCM-1 survey, 7 April 2025. Rows: surface, 0.8h, 0.6h, 0.2h, bed
% (relative height above the bed). Columns: verticals V1..V8. Velocity, m/s.
T2 = [1.157 1.223 1.142 1.391 1.329 1.249 1.297 1.279;
      1.003 1.296 1.116 1.217 1.279 1.201 1.244 1.222;
      0.883 1.130 1.185 1.021 1.243 1.149 1.183 1.174;
      0.711 1.046 1.005 0.970 0.955 0.998 1.017 1.001;
      0.566 0.906 0.866 0.930 0.863 0.933 0.934 0.931];
z_T2 = [1.0 0.8 0.6 0.2 0.0];
% GMCM-1 survey, 12 June 2025, verticals at sensors D1..D4, four points each. Velocity, m/s.
G12 = [1.48 1.47 1.20 0.99;
       1.42 1.36 1.31 1.13;
       1.77 1.68 1.50 1.23;
       1.80 1.72 1.59 1.40];
ref12 = mean(G12, 2)';                      % depth-mean velocity at D1..D4
gmcm_u = ref12 .* (6 - ref12) / 100;        % GMCM-1 permissible error, +/-(6 - V) %

%% =============================== READ ==================================
Vn = {'velocity1','velocity2','velocity3','velocity4'};
Hn = {'depth1','depth2','depth3','depth4'};
opts = detectImportOptions(input_file);
opts = setvartype(opts, 'time', 'char');
opts = setvartype(opts, [Vn, Hn, {'flow1','flow4','water_id'}], 'double');
T = readtable(input_file, opts);
t = datetime(T.time, 'InputFormat', 'yyyy-MM-dd HH:mm:ss');
[t, order] = sort(t);
T = T(order, :);
vel = T{:, Vn};
dep = T{:, Hn};
n_raw = numel(t);

%% ========================= STEP 1: CLEANING ============================
stages = {'S1a System downtime (all velocities zero)'
          'S1b Frozen transmission (database repeats previous record)'
          'S2 Database field-mapping error (D4 velocity/flow swapped, restored)'
          'S3 Instrument range'
          'S4 Moving-median MAD'};
rem_v = zeros(numel(stages), 4);
rem_h = zeros(numel(stages), 4);
ok_v = true(size(vel));
ok_h = true(size(dep));

% S1a downtime
down = all(vel == 0, 2);
m = repmat(down, 1, 4);
rem_v(1,:) = sum(m & ok_v);  rem_h(1,:) = sum(m & ok_h);
ok_v(m) = false;  ok_h(m) = false;

% S1b frozen transmission: identical to previous record in all 8 fields
frozen = [false; all(diff([vel dep]) == 0, 2)];
m = repmat(frozen, 1, 4);
rem_v(2,:) = sum(m & ok_v);  rem_h(2,:) = sum(m & ok_h);
ok_v(m) = false;  ok_h(m) = false;

% S2 database field-mapping error on D4: between 11 Apr and 2 May 2025 the
% database wrote the D4 discharge into the velocity field and the D4 velocity
% into the flow field (ids 1037-3402). The velocity is restored from the flow
% field; no record is removed at this stage.
swap = vel(:,4) > P.swap_threshold;
vel_raw = vel;                               % kept for Figure B1 and Table B1
vel(swap,4) = T.flow4(swap);                 % restore D4 velocity
rem_v(3,:) = 0;
swap_period = [min(t(swap)), max(t(swap))];
fprintf('S2: D4 velocity restored from the flow field in %d records (%s - %s)\n', ...
        sum(swap), datestr(swap_period(1)), datestr(swap_period(2)));

% S3 instrument range
mv = ~isfinite(vel) | vel < P.v_min | vel > P.v_max;
mh = ~isfinite(dep) | dep <= P.h_min | dep > P.h_max;
rem_v(4,:) = sum(mv & ok_v);  rem_h(4,:) = sum(mh & ok_h);
vel_s3 = vel;  vel_s3(mv) = NaN;  dep_s3 = dep;  dep_s3(mh) = NaN;   % record shown in Figure 5
ok_v(mv) = false;  ok_h(mh) = false;

% S4 moving-median MAD on the remaining valid samples of each sensor
mv = false(size(vel));  mh = false(size(dep));
for s = 1:4
    if ~use_mad, continue; end
    mv(:,s) = mad_flags(vel(:,s), ok_v(:,s), P.mad_window, P.mad_k);
    mh(:,s) = mad_flags(dep(:,s), ok_h(:,s), P.mad_window, P.mad_k);
end
rem_v(5,:) = sum(mv);  rem_h(5,:) = sum(mh);
ok_v(mv) = false;  ok_h(mh) = false;

vel_c = vel;  vel_c(~ok_v) = NaN;
dep_c = dep;  dep_c(~ok_h) = NaN;

C = table(T.water_id, T.time, vel_c(:,1), vel_c(:,2), vel_c(:,3), vel_c(:,4), ...
          dep_c(:,1), dep_c(:,2), dep_c(:,3), dep_c(:,4), 'VariableNames', ...
          [{'water_id','time'}, Vn, Hn]);
writetable(C, fullfile(output_folder, 'cleaned_dataset.csv'));

S = {'D1','D2','D3','D4'};
RemV = array2table([rem_v; sum(ok_v)], 'VariableNames', S, 'RowNames', [stages; {'Retained'}]);
RemH = array2table([rem_h; sum(ok_h)], 'VariableNames', S, 'RowNames', [stages; {'Retained'}]);
writetable(RemV, fullfile(tab_dir, 'removal_counts_velocity.csv'), 'WriteRowNames', true);
writetable(RemH, fullfile(tab_dir, 'removal_counts_depth.csv'),    'WriteRowNames', true);
pct_v = [rem_v; sum(ok_v)] / n_raw * 100;

% Database discharge conversion factor flow1/(v1*h1): change points
okq = ok_v(:,1) & ok_h(:,1) & vel(:,1) > 0.05;
kf = timetable(t(okq), T.flow1(okq) ./ (vel(okq,1) .* dep(okq,1)));
kd = retime(kf, 'daily', @(x) median(x, 'omitnan'));
kd = kd(~isnan(kd{:,1}), :);
cp_t = kd.Time(1);  cp_v = kd{1,1};  last = cp_v;
for i = 2:height(kd)
    if abs(kd{i,1} - last) / last > 0.15
        cp_t(end+1,1) = kd.Time(i); cp_v(end+1,1) = kd{i,1}; last = kd{i,1}; %#ok<AGROW>
    end
end
writetable(table(cp_t, cp_v, 'VariableNames', {'Date','DB_flow_factor'}), ...
           fullfile(tab_dir, 'database_flow_conversion_changes.csv'));

%% =================== STEP 2: CROSS-CORRELATION CHECK ===================
tw = t >= P.sync_start & t <= P.sync_end;
TT = timetable(t(tw), vel_c(tw,1), vel_c(tw,2), vel_c(tw,3), vel_c(tw,4));
TT = retime(TT, 'regular', @(x) mean(x, 'omitnan'), 'TimeStep', minutes(10));
G  = TT{:,:};
pairs = nchoosek(1:4, 2);
R0 = eye(4);
lag_tab = zeros(size(pairs,1), 4);
for p = 1:size(pairs,1)
    i = pairs(p,1); j = pairs(p,2);
    lags = -P.max_lag:P.max_lag;
    r = arrayfun(@(L) lagged_corr(G(:,i), G(:,j), L), lags);
    [rb, kb] = max(r);
    r0 = r(lags == 0);
    R0(i,j) = r0; R0(j,i) = r0;
    lag_tab(p,:) = [r0, lags(kb), rb, rb - r0];
end
LagT = table(strcat("D", string(pairs(:,1)), "-D", string(pairs(:,2))), ...
             lag_tab(:,1), lag_tab(:,2), lag_tab(:,3), lag_tab(:,4), ...
             'VariableNames', {'Pair','r_lag0','best_lag_samples','r_best','gain'});
writetable(LagT, fullfile(tab_dir, 'cross_correlation_lags.csv'));

%% ================= STEP 3: REFERENCE SHAPE (7 APRIL) ===================
prof_main = mean(T2, 1);                         % depth-mean velocity per vertical
r4 = pchip(P.y_v, prof_main, P.y_s);
shape = r4 / mean(r4);

%% ============== STEP 4: VALIDATION AGAINST 12 JUNE SURVEY ==============
[Wb, Wa, n_win, t_win] = window_estimates(t, vel_c, P.val_win, shape);
vb = mean(Wb, 1);  va = mean(Wa, 1);
Sb = metrics(vb, ref12);  Sa = metrics(va, ref12);

Tab3 = table(S', ref12', vb', va', (abs(vb-ref12)./ref12*100)', (abs(va-ref12)./ref12*100)', ...
             (vb-ref12)', (va-ref12)', shape', 'VariableNames', ...
             {'Sensor','GMCM1_12Jun_m_s','Doppler_before_m_s','Doppler_after_m_s', ...
              'RelErr_before_pct','RelErr_after_pct','SignedErr_before_m_s', ...
              'SignedErr_after_m_s','Shape_factor'});
writetable(Tab3, fullfile(tab_dir, 'table4_per_sensor.csv'));     % manuscript Table 4
Tab4 = table({'MAPE (%)';'MAE (m/s)';'RMSE (m/s)';'Bias (m/s)';'Pearson r (-)'}, ...
             [Sb.MAPE; Sb.MAE; Sb.RMSE; Sb.Bias; Sb.r], [Sa.MAPE; Sa.MAE; Sa.RMSE; Sa.Bias; Sa.r], ...
             'VariableNames', {'Metric','Before','After'});
writetable(Tab4, fullfile(tab_dir, 'table5_summary.csv'));       % manuscript Table 5
rec_b = mean(abs(Wb - ref12) ./ ref12 * 100, 2);
rec_a = mean(abs(Wa - ref12) ./ ref12 * 100, 2);

%% ====== STEP 5: TWO-FOLD SPATIAL SAMPLING + UNCERTAINTY BUDGET =========
odd = 1:2:8;  even = 2:2:8;
pred = nan(1,8);
pred(even) = pchip(P.y_v(odd),  prof_main(odd),  P.y_v(even));
pred(odd)  = pchip(P.y_v(even), prof_main(even), P.y_v(odd));
e2f = (pred - prof_main) ./ prof_main * 100;
spatial_mare  = mean(abs(e2f));
spatial_rrmse = sqrt(mean(e2f.^2));
% conventional alternative: linear interpolation (linear extrapolation at the ends)
pred_lin = nan(1,8);
pred_lin(even) = interp1(P.y_v(odd),  prof_main(odd),  P.y_v(even), 'linear', 'extrap');
pred_lin(odd)  = interp1(P.y_v(even), prof_main(even), P.y_v(odd),  'linear', 'extrap');
e2f_lin = (pred_lin - prof_main) ./ prof_main * 100;
TwoFold = table(compose('V%d', 1:8)', P.y_v(:), prof_main(:), pred(:), e2f(:), pred_lin(:), e2f_lin(:), ...
    'VariableNames', {'Vertical','y_m','Measured_m_s','PCHIP_m_s','PCHIP_err_pct','Linear_m_s','Linear_err_pct'});
writetable(TwoFold, fullfile(tab_dir, 'two_fold_pchip_vs_linear.csv'));
u_potok = 1 / sqrt(3);                               % %, rectangular
u_gmcm  = (6 - ref12) / sqrt(3);                     % %, rectangular, at 12 June velocities
u_c = sqrt(u_potok^2 + u_gmcm.^2 + spatial_rrmse^2); % % combined standard uncertainty
U95 = 2 * u_c;
Budget = table({'POTOK-100F velocity (+/-1 %, rectangular)'; ...
                'GMCM-1 permissible error (+/-(6-V) %, rectangular)'; ...
                'Spatial sampling (two-fold relative RMSE)'; ...
                'Combined standard uncertainty'; 'Expanded uncertainty (k = 2)'}, ...
               [u_potok; min(u_gmcm); spatial_rrmse; min(u_c); min(U95)], ...
               [u_potok; max(u_gmcm); spatial_rrmse; max(u_c); max(U95)], ...
               'VariableNames', {'Component','Min_pct','Max_pct'});
writetable(Budget, fullfile(tab_dir, 'uncertainty_budget.csv'));

%% ===================== STEP 6: SENSITIVITY ANALYSIS ====================
profs = {mean(T2,1), 'depth-mean, 5 points (main)'; T2(3,:), '0.6h point'; T2(1,:), 'surface'};
poss  = {P.y_v, 'strip centres (main)'; linspace(P.y_s(1), P.y_s(4), 8), 'verticals spanning D1-D4'};
wins  = {P.val_win, 'start-11:50 (main)'; ...
         [datetime(2025,6,12,10,0,0) datetime(2025,6,12,12,0,0)], '10:00-12:00'; ...
         [datetime(2025,6,12,0,0,0)  datetime(2025,6,12,13,0,0)], 'start-13:00'};
rows = {};
for a = 1:size(profs,1)
    for b = 1:size(poss,1)
        for c = 1:size(wins,1)
            r4s = pchip(poss{b,1}, profs{a,1}, P.y_s);
            sh  = r4s / mean(r4s);
            [B_, A_, nn] = window_estimates(t, vel_c, wins{c,1}, sh);
            mb = metrics(mean(B_,1), ref12);  ma = metrics(mean(A_,1), ref12);
            rows(end+1,:) = {profs{a,2}, poss{b,2}, wins{c,2}, nn, mb.MAPE, ma.MAPE, ma.Bias}; %#ok<AGROW>
        end
    end
end
Sens = cell2table(rows, 'VariableNames', {'Reference_profile','Positions','Doppler_window', ...
                  'N_records','MAPE_before_pct','MAPE_after_pct','Bias_after_m_s'});
writetable(Sens, fullfile(tab_dir, 'sensitivity.csv'));


%% ================= STEP 6b: BASELINE COMPARISON ========================
% Conventional alternatives calibrated on 7 April and applied unchanged on 12 June:
%   (i)  no correction; (ii) one proportional coefficient for all sensors;
%   (iii) independent proportional coefficient for each sensor; (iv) this method.
% The time of the 7 April survey was not logged; several morning windows
% (before the afternoon recession) are therefore reported.
cal_wins = {[datetime(2025,4,7,9,0,0)  datetime(2025,4,7,12,0,0)], '09:00-12:00';
            [datetime(2025,4,7,8,0,0)  datetime(2025,4,7,12,0,0)], '08:00-12:00';
            [datetime(2025,4,7,10,0,0) datetime(2025,4,7,12,0,0)], '10:00-12:00'};
brow = {};
for c = 1:size(cal_wins,1)
    Ba = window_estimates(t, vel_c, cal_wins{c,1}, shape);
    da = mean(Ba, 1);
    K  = mean(r4) / mean(da);             % single proportional coefficient
    k  = r4 ./ da;                        % per-sensor coefficients
    brow(end+1,:) = {cal_wins{c,2}, Sb.MAPE, metrics(vb*K, ref12).MAPE, ...
                     metrics(vb.*k, ref12).MAPE, Sa.MAPE, K, mat2str(k,3)}; %#ok<AGROW>
end
Base = cell2table(brow, 'VariableNames', {'Calibration_window_7Apr','MAPE_no_correction', ...
       'MAPE_single_coefficient','MAPE_per_sensor_coefficients','MAPE_reference_shape', ...
       'Single_coefficient','Per_sensor_coefficients'});
writetable(Base, fullfile(tab_dir, 'baseline_comparison.csv'));

%% ============ STEP 6c: BOOTSTRAP INTERVALS (TABLE 4) ===================
% Exact percentile bootstrap over all 4^4 resamples of the four locations;
% Pearson r interval from Fisher z with n = 4 (standard error 1).
idx = dec2base(0:255, 4) - '0' + 1;
bs = zeros(256, 8);
for q = 1:256
    ii = idx(q,:);
    mb = metrics(vb(ii), ref12(ii)); ma = metrics(va(ii), ref12(ii));
    bs(q,:) = [mb.MAPE ma.MAPE mb.MAE ma.MAE mb.RMSE ma.RMSE mb.Bias ma.Bias];
end
pct = @(x) [prctile_simple(x, 2.5) prctile_simple(x, 97.5)];
fz  = @(r) tanh(atanh(r) + [-1.96 1.96]);
CI = [pct(bs(:,1)) pct(bs(:,2)); pct(bs(:,3)) pct(bs(:,4)); pct(bs(:,5)) pct(bs(:,6)); ...
      pct(bs(:,7)) pct(bs(:,8)); fz(Sb.r) fz(Sa.r)];
Tab4.CI_before_low = CI(:,1); Tab4.CI_before_high = CI(:,2);
Tab4.CI_after_low  = CI(:,3); Tab4.CI_after_high  = CI(:,4);
writetable(Tab4, fullfile(tab_dir, 'table5_summary.csv'));

%% ============== STEP 6d: INDICATIVE DISCHARGE COMPARISON ===============
% Mid-section discharge over the four sensor strips (b = B/4) with the local
% depths at the four GMCM-1 verticals on 12 June 2025. Side-slope areas are
% excluded; the comparison is relative.
h12 = [0.55 0.47 0.45 0.40];                 % m, local depth at D1..D4 verticals
bq  = P.B / 4;
Qr = sum(ref12 .* h12 * bq); Qb = sum(vb .* h12 * bq); Qa = sum(va .* h12 * bq);
Qtab = table({'GMCM-1 reference';'Doppler before correction';'Doppler after correction'}, ...
             [Qr; Qb; Qa], [0; (Qb/Qr-1)*100; (Qa/Qr-1)*100], ...
             'VariableNames', {'Estimate','Q_bed_strips_m3_s','Difference_pct'});
writetable(Qtab, fullfile(tab_dir, 'discharge_comparison.csv'));

% Table B1: D4 database field-mapping error (S2)
pre = t < min(t(swap));
r_d2 = @(m) corr_ok(vel_c(:,4), vel_c(:,2), m);
f4 = T.flow4;  wid = T.water_id;
TA2 = table({'Sensor'; 'Database water_id range'; 'First record'; 'Last record'; 'Affected records'; ...
             'Content of velocity field: discharge, min-max (m3/h)'; ...
             'Content of discharge field: velocity, min-max (m/s)'; ...
             'Restored velocities outside 0.02-2 m/s'; 'Records removed by S2'; ...
             'r with cleaned D2 velocity, before the error (3-11 Apr 2025)'; ...
             'r with cleaned D2 velocity, restored D4 velocity during the error'}, ...
            {'D4'; sprintf('%d-%d', min(wid(swap)), max(wid(swap))); ...
             char(datetime(min(t(swap)), 'Format', 'yyyy-MM-dd HH:mm:ss')); ...
             char(datetime(max(t(swap)), 'Format', 'yyyy-MM-dd HH:mm:ss')); sprintf('%d', nnz(swap)); ...
             sprintf('%.0f-%.0f', min(vel_raw(swap,4)), max(vel_raw(swap,4))); ...
             sprintf('%.2f-%.2f', min(f4(swap)), max(f4(swap))); ...
             sprintf('%d', nnz(f4(swap) < P.v_min | f4(swap) > P.v_max)); '0'; ...
             sprintf('%.2f', r_d2(pre)); sprintf('%.2f', r_d2(swap))}, ...
            'VariableNames', {'Item', 'Value'});
writetable(TA2, fullfile(tab_dir, 'tableB1_field_mapping.csv'));

%% ============================ STEP 7: FIGURES ==========================
% Every panel is saved as a separate file (PNG 600 dpi + vector PDF), so the
% panels can be assembled freely. Every axis carries a quantity and a unit;
% dimensionless or categorical axes are marked (-).
fig_records(t, vel_s3, dep_s3, P, true,  swap_period, fullfile(fig_dir, 'Fig05_corrected'));
fig_mapping(t, vel_raw(:,4), T.flow4, vel_s3(:,2), swap, P, fullfile(fig_dir, 'FigB1_field_mapping'));
fig_records(t, vel_c, dep_c, P, false, swap_period, fullfile(fig_dir, 'Fig06_cleaned'));

fig_flow({'Telemetry archive, four POTOK-100F sensors', sprintf('%d ten-minute records, 3 Apr 2025 - 20 Mar 2026', n_raw);
          'Data cleaning (Figure 8)', 'downtime, database errors, instrument range, moving-median MAD';
          'Synchronisation check', sprintf('pairwise cross-correlation, lags within \\pm%d samples (\\pm2 h)', P.max_lag);
          'Reference shape, 7 Apr 2025 GMCM-1 survey', 'depth-mean velocity at 8 verticals \rightarrow 4 sensor positions';
          'Reconstruction', 'mean Doppler velocity (t) \times shape factor s_i';
          'Independent validation, 12 Jun 2025 GMCM-1 survey', 'MAPE, MAE, RMSE, bias, r; sensitivity analysis'}, ...
         P, fullfile(fig_dir, 'Fig07_processing_sequence'));

lbl = @(r) sprintf('D1 %.1f%%, D2 %.1f%%, D3 %.1f%%, D4 %.1f%%', pct_v(r,1), pct_v(r,2), pct_v(r,3), pct_v(r,4));
fig_flow({'Raw records', sprintf('N = %d', n_raw);
          'S1a  System downtime', sprintf('all four velocities zero: %.1f%%', pct_v(1,1));
          'S1b  Frozen transmission (database)', sprintf('record repeats the previous record: %.1f%%', pct_v(2,1));
          'S2  Database field-mapping error', sprintf('D4 velocity/flow swapped, %s - %s: %d records restored, none removed', ...
               datestr(swap_period(1),'dd mmm'), datestr(swap_period(2),'dd mmm yyyy'), sum(swap));
          'S3  Instrument range', ['0.02-2 m/s: ' lbl(4)];
          'S4  Moving-median MAD (25 samples, 3 MAD)', lbl(5);
          'Retained velocity records', lbl(6)}, ...
         P, fullfile(fig_dir, 'Fig08_cleaning_stages'));

fig_corr(R0, P, fullfile(fig_dir, 'Fig09_intersensor_correlation'));
fig_box(t, vel_c, P, fullfile(fig_dir, 'Fig10_velocity_distribution'));
fig_one_to_one(ref12, vb, va, Wb, Wa, gmcm_u, n_win, P, fullfile(fig_dir, 'Fig12a_one_to_one'));
fig_signed_error(ref12, vb, va, n_win, P, fullfile(fig_dir, 'Fig12b_signed_error'));
fig_rel_error(ref12, vb, va, n_win, P, fullfile(fig_dir, 'Fig11_relative_error'));
ci14 = [Sb.MAPE Sa.MAPE CI(1,:); Sb.RMSE Sa.RMSE CI(3,:)];
fig_profile(prof_main, ref12, vb, va, Wb, Wa, gmcm_u, n_win, ci14, P, fullfile(fig_dir, 'Fig14_cross_channel_profile'));
fig_twofold_profile(prof_main, pred, P, fullfile(fig_dir, 'Fig13a_two_fold_profile'));
fig_twofold_error(e2f, e2f_lin, prof_main, P, fullfile(fig_dir, 'Fig13b_two_fold_error'));
fig_window_series(t_win, Wb, Wa, ref12, P, fullfile(fig_dir, 'Fig12c_validation_time_series'));
fig_vertical(T2, z_T2, P, fullfile(fig_dir, 'Fig15_measured_vertical_profiles_7Apr'));

%% ======================= STEP 8: 3D ANIMATION ==========================
anim_file = '';
if make_animation
    anim_file = animate_3d(t, vel_c, prof_main, T2, z_T2, P, ...
        fullfile(fig_dir, 'Animation_3D_reconstructed_field'), ...
        datetime(2025,4,7), datetime(2025,6,12,23,59,0), 240);
end

%% =============================== SUMMARY ===============================
fid = fopen(fullfile(output_folder, 'summary.txt'), 'w');
fprintf(fid, 'Raw records: %d (%s to %s)\n', n_raw, datestr(t(1)), datestr(t(end)));
fprintf(fid, 'D4 velocity/flow swap (velocity restored from flow field): %s to %s, %d records\n', datestr(swap_period(1)), datestr(swap_period(2)), sum(swap));
fprintf(fid, '\nRemoval, %% of raw records (velocity):\n');
for k = 1:size(pct_v,1)
    fprintf(fid, '  %-62s %6.1f %6.1f %6.1f %6.1f\n', RemV.Properties.RowNames{k}, pct_v(k,:));
end
fprintf(fid, '\nRecords removed per stage (velocity, counts D1-D4):\n');
for k = 1:size(RemV,1)
    fprintf(fid, '  %-62s %6d %6d %6d %6d\n', RemV.Properties.RowNames{k}, RemV{k,:});
end
fprintf(fid, '\nRecords removed per stage (depth, counts D1-D4):\n');
for k = 1:size(RemH,1)
    fprintf(fid, '  %-62s %6d %6d %6d %6d\n', RemH.Properties.RowNames{k}, RemH{k,:});
end
fprintf(fid, '\nTwo-fold test: PCHIP MARE %.2f %%, rRMSE %.2f %%; linear MARE %.2f %%, rRMSE %.2f %%\n', ...
        mean(abs(e2f)), sqrt(mean(e2f.^2)), mean(abs(e2f_lin)), sqrt(mean(e2f_lin.^2)));
fprintf(fid, '\nValidation window: %s to %s, %d records\n', datestr(t_win(1)), datestr(t_win(end)), n_win);
fprintf(fid, 'Shape factors: %s\n', mat2str(shape, 4));
fprintf(fid, 'MAPE %.2f -> %.2f %%, MAE %.3f -> %.3f m/s, RMSE %.3f -> %.3f m/s, bias %+.3f -> %+.3f m/s, r %.3f -> %.3f\n', ...
        Sb.MAPE, Sa.MAPE, Sb.MAE, Sa.MAE, Sb.RMSE, Sa.RMSE, Sb.Bias, Sa.Bias, Sb.r, Sa.r);
fprintf(fid, 'Per-record MAPE: before %.2f (%.2f-%.2f), after %.2f (%.2f-%.2f)\n', ...
        mean(rec_b), min(rec_b), max(rec_b), mean(rec_a), min(rec_a), max(rec_a));
fprintf(fid, 'Two-fold spatial sampling: mean absolute relative error %.2f %%, relative RMSE %.2f %%\n', spatial_mare, spatial_rrmse);
fprintf(fid, 'Uncertainty: u_c %.2f-%.2f %%, U(k=2) %.1f-%.1f %%\n', min(u_c), max(u_c), min(U95), max(U95));
fprintf(fid, 'Baselines (09:00-12:00 calibration): single coefficient %.2f %%, per-sensor %.2f %%\n', Base.MAPE_single_coefficient(1), Base.MAPE_per_sensor_coefficients(1));
fprintf(fid, 'Discharge over bed strips: before %+.2f %%, after %+.2f %%\n', (Qb/Qr-1)*100, (Qa/Qr-1)*100);
fprintf(fid, 'Sensitivity: MAPE after %.2f-%.2f %% over %d variants\n', min(Sens.MAPE_after_pct), max(Sens.MAPE_after_pct), height(Sens));
if ~isempty(anim_file), fprintf(fid, '3D animation: %s\n', anim_file); end
fclose(fid);
type(fullfile(output_folder, 'summary.txt'));
fprintf('\nFigures: %s\nTables:  %s\n', fig_dir, tab_dir);
end

%% ======================================================================
%%                           LOCAL FUNCTIONS
%% ======================================================================
function apply_style(P)
if ~any(strcmpi(listfonts, P.font))
    warning('Font "%s" is not installed; MATLAB will substitute another font.', P.font);
end
set(groot, 'defaultAxesFontName', P.font, 'defaultAxesFontSize', P.fs, ...
    'defaultTextFontName', P.font, 'defaultTextFontSize', P.fs, ...
    'defaultLegendFontName', P.font, 'defaultLegendFontSize', P.fs, ...
    'defaultColorbarFontName', P.font, 'defaultColorbarFontSize', P.fs, ...
    'defaultAxesLabelFontSizeMultiplier', 1, 'defaultAxesTitleFontSizeMultiplier', 1, ...
    'defaultAxesTitleFontWeight', 'normal', 'defaultAxesLineWidth', 0.8, ...
    'defaultAxesBox', 'off', 'defaultAxesXGrid', 'on', 'defaultAxesYGrid', 'on', ...
    'defaultAxesGridColor', [0.85 0.85 0.85], 'defaultAxesGridAlpha', 1, ...
    'defaultAxesTickDir', 'out', 'defaultFigureColor', 'w', ...
    'defaultLegendBox', 'off');
end

function flags = mad_flags(x, ok, win, k)
flags = false(size(x));
idx = find(ok);
if numel(idx) < 5, return; end
s = x(idx);
med = movmedian(s, win);
mad = movmedian(abs(s - med), win);
sig = 1.4826 * mad;
f = abs(s - med) > k * sig & sig > 0;
flags(idx(f)) = true;
end

function r = lagged_corr(x, y, L)
if L >= 0, p = x(1:end-L); q = y(1+L:end);
else,      p = x(1-L:end); q = y(1:end+L); end
m = ~(isnan(p) | isnan(q));
if nnz(m) < 30, r = NaN; return; end
c = corrcoef(p(m), q(m)); r = c(1,2);
end

function [before, after, n, tw] = window_estimates(t, vel_c, win, shape)
in = t >= win(1) & t <= win(2) & all(~isnan(vel_c), 2);
before = vel_c(in, :);
after  = mean(before, 2) .* shape;
n  = nnz(in);
tw = t(in);
end

function v = prctile_simple(x, p)
% Percentile with linear interpolation (no Statistics Toolbox required).
x = sort(x(:)); n = numel(x);
r = p/100 * (n - 1) + 1; lo = floor(r); hi = ceil(r);
v = x(lo) + (r - lo) * (x(hi) - x(lo));
end

function ci = boot_mean_ci(x)
% Exact 95 % percentile bootstrap interval of the mean of x.
% All n^n resamples with replacement are represented by the nchoosek(2n-1, n-1)
% distinct count vectors c (stars and bars), each with multinomial weight
% n!/prod(c_k!)/n^n. The interval is [first mean with cumulative weight
% >= 0.025, first mean with cumulative weight >= 0.975]; identical to the
% Python function boot_mean_ci.
x = x(:); n = numel(x);
bars = nchoosek(1:2*n-1, n-1); m0 = size(bars, 1);
c = diff([zeros(m0, 1) bars repmat(2*n, m0, 1)], 1, 2) - 1;
w = exp(gammaln(n + 1) - sum(gammaln(c + 1), 2) - n * log(n));
m = c * x / n;
[m, o] = sort(m); w = cumsum(w(o));
ci = [m(find(w >= 0.025, 1)) m(find(w >= 0.975, 1))];
end

function M = metrics(est, ref)
e = est - ref;
M.MAPE = mean(abs(e) ./ ref) * 100;
M.MAE  = mean(abs(e));
M.RMSE = sqrt(mean(e.^2));
M.Bias = mean(e);
c = corrcoef(est, ref); M.r = c(1,2);
end

function [tt, yy] = gapped(t, y, gap_min)
ok = ~isnan(y); t = t(ok); y = y(ok);
br = [false; minutes(diff(t)) > gap_min];
nb = nnz(br);
tt = NaT(numel(t) + nb, 1); yy = nan(numel(t) + nb, 1);
k = 0;
for i = 1:numel(t)
    if br(i), k = k + 1; tt(k) = t(i-1) + minutes(1); end
    k = k + 1; tt(k) = t(i); yy(k) = y(i);
end
end

function save_fig(fig, base)
exportgraphics(fig, [base '.png'], 'Resolution', 600);
exportgraphics(fig, [base '.pdf'], 'ContentType', 'vector');
close(fig);
end

function [fig, ax] = new_fig(w, h)
fig = figure('Units', 'centimeters', 'Position', [2 2 w h]);
ax = axes(fig); hold(ax, 'on');
end

function fig_records(t, vel, dep, P, is_corr, ~, prefix)
% Figure 5 (is_corr = true): record after the field-mapping correction (S2) and the
% instrument-range check (S3); Figure 6 (is_corr = false): record after all stages.
% One file per sensor and quantity: <prefix>_D1_velocity, <prefix>_D1_depth, ...
nd = char(8211);
if is_corr, nm = ['after S2' nd 'S3']; else, nm = ['after S1a' nd 'S4']; end
for s = 1:4
    % ---- velocity ----
    [fig, ax] = new_fig(26, 13);
    [tt, yy] = gapped(t, vel(:,s), 30);
    hl = plot(ax, tt, yy, 'Color', P.col(s,:), 'LineWidth', 0.8);
    hb = yline(ax, P.v_max, ':', 'Color', P.c_after, 'LineWidth', 1.6);
    if is_corr
        yline(ax, P.v_min, ':', 'Color', P.c_after, 'LineWidth', 1.6, 'HandleVisibility', 'off');
        lim_lbl = ['Instrument range (0.02' nd '2 m/s)'];
    else
        lim_lbl = 'Upper instrument limit (2 m/s)';
    end
    ylim(ax, [0 2.2]); ylabel(ax, 'Velocity (m/s)');
    [hc, hv] = time_axis(ax, P);
    put_legend(ax, [hl hb hc hv], {sprintf('D%d velocity, %s', s, nm), lim_lbl, ...
               'GMCM-1 survey 7 Apr 2025 (calibration)', 'GMCM-1 survey 12 Jun 2025 (validation)'});
    save_fig(fig, sprintf('%s_D%d_velocity', prefix, s));

    % ---- depth ----
    [fig, ax] = new_fig(26, 13);
    [tt, yy] = gapped(t, dep(:,s), 30);
    hl = plot(ax, tt, yy, 'Color', P.col(s,:), 'LineWidth', 0.8);
    ylim(ax, [0 900]); ylabel(ax, 'Water depth above sensor (mm)');
    [hc, hv] = time_axis(ax, P);
    put_legend(ax, [hl hc hv], {sprintf('D%d water depth, %s', s, nm), ...
               'GMCM-1 survey 7 Apr 2025 (calibration)', 'GMCM-1 survey 12 Jun 2025 (validation)'});
    save_fig(fig, sprintf('%s_D%d_depth', prefix, s));
end
end

function fig_mapping(t, vel_raw4, flow4, vel2, swap, P, base)
% Figure B1: D4 velocity before, during and after the database field-mapping error
% (S2), 3 April - 10 May 2025. During the error the D4 velocity is taken from the
% discharge field; the discharge values found in the velocity field (m3/h) are not
% plotted but summarised in Table B1. D2 (after S3) is shown for comparison.
nd = char(8211);
win = t >= datetime(2025,4,3) & t < datetime(2025,5,10);
t0 = min(t(swap));  t1 = max(t(swap));
ser = @(y, m) gapped(t, nan_out(y, m & win & y >= P.v_min & y <= P.v_max), 30);
[fig, ax] = new_fig(26, 13);
[tt, yy] = ser(vel2, true(size(swap)));  h0 = plot(ax, tt, yy, 'Color', [0.62 0.62 0.62], 'LineWidth', 0.6);
[tt, yy] = ser(vel_raw4, ~swap);         h1 = plot(ax, tt, yy, 'Color', P.c_before, 'LineWidth', 0.8);
[tt, yy] = ser(flow4, swap);             h2 = plot(ax, tt, yy, 'Color', P.c_after, 'LineWidth', 0.8);
ylim(ax, [0 1.6]); ylabel(ax, 'Velocity (m/s)');
xlim(ax, [datetime(2025,4,3) datetime(2025,5,10)]);
xs = ruler2num([t0 t1], ax.XAxis);               % shaded error period, drawn behind the lines
hs = patch(ax, [xs(1) xs(2) xs(2) xs(1)], [0 0 1.6 1.6], [0.93 0.93 0.93], 'EdgeColor', 'none');
uistack(hs, 'bottom');
xticks(ax, datetime(2025,4,7):caldays(7):datetime(2025,5,5)); xtickformat(ax, 'dd MMM');
xlabel(ax, 'Date (day, month 2025)');
try, ax.XAxis.SecondaryLabel.Visible = 'off'; catch, end   % no extra year label
put_legend(ax, [h1 h2 h0 hs], {'D4 velocity field (correct mapping)', ...
           'D4 velocity restored from the discharge field (S2)', 'D2 velocity after S3 (for comparison)', ...
           sprintf('Field-mapping error, %s %s %s (%s records)', char(datetime(t0, 'Format', 'dd MMM')), nd, ...
                   char(datetime(t1, 'Format', 'dd MMM yyyy')), regexprep(num2str(nnz(swap)), '(\d)(?=(\d{3})+$)', '$1,'))});
save_fig(fig, base);
end

function y = nan_out(y, keep)
y(~keep) = NaN;
end

function r = corr_ok(a, b, m)
m = m & isfinite(a) & isfinite(b);
c = corrcoef(a(m), b(m));  r = c(1, 2);
end

function [hc, hv] = time_axis(ax, P)
hc = xline(ax, P.cal_date, '--', 'Color', P.grey, 'LineWidth', 1.2);
hv = xline(ax, P.val_date, '-.', 'Color', P.grey, 'LineWidth', 1.2);
xlim(ax, [datetime(2025,4,1) datetime(2026,4,1)]);
xticks(ax, datetime(2025, 4:2:16, 1));
xtickformat(ax, 'MMM yyyy');
xlabel(ax, 'Date (month, year)');
end

function put_legend(ax, h, labels)
legend(ax, h, labels, 'Location', 'northoutside', 'Orientation', 'horizontal', 'NumColumns', 2);
end

function fig_flow(boxes, P, base)
n = size(boxes, 1);
fig = figure('Units', 'centimeters', 'Position', [2 2 26 3.1*n]);
ax = axes(fig, 'Position', [0 0 1 1]); axis(ax, 'off'); hold(ax, 'on');
xlim(ax, [0 1]); ylim(ax, [0 n]);
for k = 1:n
    y0 = n - k + 0.15; h = 0.7;
    rectangle(ax, 'Position', [0.04 y0 0.92 h], 'Curvature', 0.12, ...
              'FaceColor', [0.95 0.97 0.99], 'EdgeColor', P.c_before, 'LineWidth', 1.2);
    text(ax, 0.5, y0 + 0.47, boxes{k,1}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
    text(ax, 0.5, y0 + 0.20, boxes{k,2}, 'HorizontalAlignment', 'center');
    if k < n
        plot(ax, [0.5 0.5], [y0 y0 - 0.25], '-', 'Color', P.c_before, 'LineWidth', 1.2);
        plot(ax, 0.5, y0 - 0.25, 'v', 'MarkerFaceColor', P.c_before, 'MarkerEdgeColor', P.c_before, 'MarkerSize', 7);
    end
end
save_fig(fig, base);
end

function fig_corr(R, P, base)
fig = figure('Units', 'centimeters', 'Position', [2 2 20 16]);
ax = axes(fig);
imagesc(ax, R); axis(ax, 'image'); caxis(ax, [-1 1]);
n = 128; c1 = [0.106 0.392 0.745]; c2 = [0.70 0.10 0.10]; w = [1 1 1];
colormap(ax, [interp1([0 1], [c1; w], linspace(0,1,n)); interp1([0 1], [w; c2], linspace(0,1,n))]);
cb = colorbar(ax); cb.Label.String = ['Pearson correlation coefficient, r ' P.dimless];
cb.Label.FontName = P.font; cb.Label.FontSize = P.fs;
for i = 1:4
    for j = 1:4
        tc = 'k'; if abs(R(i,j)) > 0.6, tc = 'w'; end
        text(ax, j, i, sprintf('%.2f', R(i,j)), 'HorizontalAlignment', 'center', 'Color', tc);
    end
end
set(ax, 'XTick', 1:4, 'YTick', 1:4, 'XTickLabel', {'D1','D2','D3','D4'}, ...
        'YTickLabel', {'D1','D2','D3','D4'}, 'XGrid', 'off', 'YGrid', 'off', 'TickLength', [0 0]);
xlabel(ax, ['Sensor ' P.dimless]); ylabel(ax, ['Sensor ' P.dimless]);
save_fig(fig, base);
end

function fig_box(t, vel_c, P, base)
in = t >= datetime(2025,4,3) & t <= datetime(2025,6,12,11,50,0);
[fig, ax] = new_fig(22, 16);
for s = 1:4
    v = vel_c(in, s); v = v(~isnan(v));
    boxchart(ax, s * ones(size(v)), v, 'BoxFaceColor', P.col(s,:), 'BoxFaceAlpha', 0.75, ...
             'MarkerStyle', 'none', 'WhiskerLineColor', 'k', 'BoxWidth', 0.5);
    text(ax, s, 2.25, sprintf('CV %.1f%%\nn = %d', std(v)/mean(v)*100, numel(v)), ...
         'HorizontalAlignment', 'center');
end
set(ax, 'XTick', 1:4, 'XTickLabel', {'D1','D2','D3','D4'}, 'XGrid', 'off');
xlim(ax, [0.4 4.6]); ylim(ax, [0 2.6]);
xlabel(ax, ['Sensor ' P.dimless]); ylabel(ax, 'Velocity (m/s)');
save_fig(fig, base);
end

function fig_one_to_one(ref, vb, va, Wb, Wa, gu, n, P, base)
[fig, ax] = new_fig(18, 18);
lo = 1.1; hi = 1.75;
plot(ax, [lo hi], [lo hi], '--', 'Color', P.grey, 'LineWidth', 1);
errorbar(ax, ref, vb, vb - min(Wb), max(Wb) - vb, gu, gu, 'o', 'Color', P.c_before, ...
         'MarkerFaceColor', P.c_before, 'MarkerSize', 9, 'LineWidth', 1, 'CapSize', 6);
errorbar(ax, ref, va, va - min(Wa), max(Wa) - va, gu, gu, 's', 'Color', P.c_after, ...
         'MarkerFaceColor', P.c_after, 'MarkerSize', 9, 'LineWidth', 1, 'CapSize', 6);
for s = 1:4
    % label to the left of the horizontal error bar, so it does not cover the bar
    text(ax, ref(s) - gu(s) - 0.008, vb(s), sprintf('D%d', s), 'HorizontalAlignment', 'right', ...
         'VerticalAlignment', 'middle');
end
axis(ax, 'square'); xlim(ax, [lo hi]); ylim(ax, [lo hi]);
xlabel(ax, 'GMCM-1 velocity, 12 Jun 2025 (m/s)'); ylabel(ax, 'Doppler velocity (m/s)');
legend(ax, {'1:1 line', sprintf('Before correction (n = %d)', n), sprintf('After correction (n = %d)', n)}, ...
       'Location', 'northwest');
save_fig(fig, base);
end

function fig_signed_error(ref, vb, va, n, P, base)
[fig, ax] = new_fig(20, 16);
b = bar(ax, 1:4, [vb - ref; va - ref]', 'grouped', 'BarWidth', 0.8);
b(1).FaceColor = P.c_before; b(2).FaceColor = P.c_after;
yline(ax, 0, 'k-', 'LineWidth', 1, 'HandleVisibility', 'off');
set(ax, 'XTick', 1:4, 'XTickLabel', {'D1','D2','D3','D4'}, 'XGrid', 'off');
xlabel(ax, ['Sensor ' P.dimless]); ylabel(ax, 'Signed error, Doppler - GMCM-1 (m/s)');
legend(ax, {sprintf('Before correction (n = %d)', n), sprintf('After correction (n = %d)', n)}, ...
       'Location', 'southwest');
save_fig(fig, base);
end

function fig_rel_error(ref, vb, va, n, P, base)
eb = abs(vb - ref) ./ ref * 100; ea = abs(va - ref) ./ ref * 100;
[fig, ax] = new_fig(22, 16);
b = bar(ax, 1:4, [eb; ea]', 'grouped', 'BarWidth', 0.8);
b(1).FaceColor = P.c_before; b(2).FaceColor = P.c_after;
for k = 1:2
    xe = b(k).XEndPoints; ye = b(k).YEndPoints;
    for s = 1:4
        text(ax, xe(s), ye(s) + 0.4, sprintf('%.1f', ye(s)), 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'bottom');
    end
end
set(ax, 'XTick', 1:4, 'XTickLabel', {'D1','D2','D3','D4'}, 'XGrid', 'off');
ylim(ax, [0 34]); xlabel(ax, ['Sensor ' P.dimless]); ylabel(ax, 'Absolute relative error (%)');
legend(ax, {sprintf('Before correction, MAPE %.1f%% (n = %d)', mean(eb), n), ...
            sprintf('After correction, MAPE %.1f%% (n = %d)', mean(ea), n)}, 'Location', 'northwest');
save_fig(fig, base);
end

function fig_profile(prof, ref, vb, va, Wb, Wa, gu, n, ci, P, base)
% ci rows: [before after CI_before_low CI_before_high CI_after_low CI_after_high]
% for MAPE (row 1) and RMSE (row 2); bars on the Doppler values: min-max of the
% n records of the validation window.
nd = char(8211);
yy = linspace(P.y_v(1), P.y_v(end), 300);
sc = pchip(P.y_v, prof, yy) / mean(pchip(P.y_v, prof, P.y_s));
[fig, ax] = new_fig(30, 18);
plot(ax, yy, mean(vb) * sc, '-', 'Color', P.c_after, 'LineWidth', 2);
errorbar(ax, P.y_s, vb, vb - min(Wb), max(Wb) - vb, 'o', 'Color', P.c_before, ...
         'MarkerFaceColor', P.c_before, 'MarkerEdgeColor', 'w', 'MarkerSize', 10, 'LineWidth', 1, 'CapSize', 6);
errorbar(ax, P.y_s, va, va - min(Wa), max(Wa) - va, 's', 'Color', P.c_after, ...
         'MarkerFaceColor', P.c_after, 'MarkerEdgeColor', 'w', 'MarkerSize', 10, 'LineWidth', 1, 'CapSize', 6);
errorbar(ax, P.y_s, ref, gu, 'kd', 'MarkerFaceColor', 'k', 'MarkerSize', 7, 'LineWidth', 1, 'CapSize', 6);
for s = 1:4
    text(ax, P.y_s(s) + 0.8, 1.02, sprintf('D%d', s), 'HorizontalAlignment', 'left', ...
         'VerticalAlignment', 'bottom');
end
text(ax, 0.02, 0.97, {sprintf('%d records per sensor, 4 sensor%sreference pairs', n, nd), ...
     sprintf('MAPE: %.1f%% (95%% CI %.1f%s%.1f) \\rightarrow %.1f%% (%.1f%s%.1f)', ...
             ci(1,1), ci(1,3), nd, ci(1,4), ci(1,2), ci(1,5), nd, ci(1,6)), ...
     sprintf('RMSE: %.3f m/s (%.3f%s%.3f) \\rightarrow %.3f m/s (%.3f%s%.3f)', ...
             ci(2,1), ci(2,3), nd, ci(2,4), ci(2,2), ci(2,5), nd, ci(2,6))}, ...
     'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
     'BackgroundColor', 'w', 'EdgeColor', P.grey, 'Margin', 4);
xlim(ax, [0 P.B]); ylim(ax, [1.0 1.9]);
xlabel(ax, 'Transverse distance from left toe of the bed (m)'); ylabel(ax, 'Depth-averaged velocity (m/s)');
legend(ax, {'Reconstructed profile (7 Apr shape \times Doppler mean)', ...
            sprintf('Doppler before correction (n = %d, bars: min%smax)', n, nd), ...
            sprintf('Doppler after correction (n = %d, bars: min%smax)', n, nd), ...
            'GMCM-1, 12 Jun 2025 (bars: permissible error)'}, ...
       'Location', 'northoutside', 'Orientation', 'horizontal', 'NumColumns', 2);
save_fig(fig, base);
end

function fig_twofold_profile(prof, pred, P, base)
[fig, ax] = new_fig(24, 16);
gu = prof .* (6 - prof) / 100;                       % GMCM-1 permissible error, +/-(6 - V) %
errorbar(ax, P.y_v, prof, gu, 'k-o', 'MarkerFaceColor', 'k', 'LineWidth', 1.5, 'CapSize', 6);
plot(ax, P.y_v(2:2:8), pred(2:2:8), 's', 'Color', P.c_before, 'MarkerFaceColor', P.c_before, 'MarkerSize', 9);
plot(ax, P.y_v(1:2:7), pred(1:2:7), '^', 'Color', P.c_after, 'MarkerFaceColor', P.c_after, 'MarkerSize', 9);
xlim(ax, [0 P.B]);
xlabel(ax, 'Transverse distance from left toe of the bed (m)'); ylabel(ax, 'Depth-averaged velocity (m/s)');
legend(ax, {'Measured, 7 Apr 2025 (bars: GMCM-1 permissible error)', ...
            'Predicted from odd verticals (n = 4)', 'Predicted from even verticals (n = 4)'}, ...
       'Location', 'southeast');
save_fig(fig, base);
end

function fig_twofold_error(e2f, e2f_lin, prof, P, base)
% Bars: absolute relative error at each held-out vertical; legend: mean with
% exact 95 % bootstrap interval over the 8 verticals; dashed marks: GMCM-1
% permissible error (6 - V) % at each vertical.
nd = char(8211);
a = abs(e2f); b = abs(e2f_lin);
ca = boot_mean_ci(a); cb = boot_mean_ci(b);
[fig, ax] = new_fig(22, 16);
hb = bar(ax, 1:8, [a; b]', 'grouped', 'BarWidth', 0.8);
hb(1).FaceColor = P.c_after;  hb(2).FaceColor = P.c_before;
hp = gobjects(1, 8);
for v = 1:8
    hp(v) = plot(ax, [v - 0.45 v + 0.45], [6 - prof(v) 6 - prof(v)], 'k--', 'LineWidth', 1.2);
end
set(ax, 'XTick', 1:8, 'XTickLabel', compose('V%d', 1:8), 'XGrid', 'off');
xlabel(ax, ['Held-out GMCM-1 vertical ' P.dimless]); ylabel(ax, 'Absolute relative error (%)');
lg = legend(ax, [hp(1) hb(1) hb(2)], ...
       {['GMCM-1 permissible error, (6 ' char(8722) ' V)%'], ...
        sprintf('PCHIP: mean %.2f%% (95%% CI %.2f%s%.2f%%)', mean(a), ca(1), nd, ca(2)), ...
        sprintf('Linear: mean %.2f%% (95%% CI %.2f%s%.2f%%)', mean(b), cb(1), nd, cb(2))}, ...
       'Location', 'northeast');
title(lg, 'n = 8 held-out verticals (4 per fold)', 'FontWeight', 'normal');
save_fig(fig, base);
end

function fig_window_series(tw, Wb, Wa, ref, P, base)
% Doppler velocity in the validation window before and after correction,
% with the GMCM-1 depth-mean velocity at each sensor as a horizontal line.
[fig, ax] = new_fig(26, 16);
h = gobjects(1, 4);
for s = 1:4
    plot(ax, tw, Wb(:,s), '--o', 'Color', P.col(s,:), 'MarkerSize', 6, 'LineWidth', 1.0, ...
         'HandleVisibility', 'off');
    h(s) = plot(ax, tw, Wa(:,s), '-s', 'Color', P.col(s,:), 'MarkerFaceColor', P.col(s,:), ...
         'MarkerSize', 6, 'LineWidth', 1.4);
    yline(ax, ref(s), ':', 'Color', P.col(s,:), 'LineWidth', 2, 'HandleVisibility', 'off');
end
hb = plot(ax, NaT, NaN, 'k--o', 'MarkerSize', 6);
ha = plot(ax, NaT, NaN, 'k-s', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
hr = plot(ax, NaT, NaN, 'k:', 'LineWidth', 2);
xlabel(ax, 'Time, 12 Jun 2025 (hh:mm)'); ylabel(ax, 'Velocity (m/s)');
xtickformat(ax, 'HH:mm');
legend(ax, [h hb ha hr], {'D1','D2','D3','D4','Before correction','After correction', ...
       'GMCM-1 depth-mean velocity'}, 'Location', 'northoutside', 'Orientation', 'horizontal', 'NumColumns', 4);
save_fig(fig, base);
end

function fig_vertical(T2, z, P, base)
[fig, ax] = new_fig(20, 17);
cm = interp1([0 1], [0.62 0.78 0.93; 0.05 0.24 0.50], linspace(0, 1, 8));
for k = 1:8
    plot(ax, T2(:,k), z, '-o', 'Color', cm(k,:), 'MarkerFaceColor', cm(k,:), 'LineWidth', 1.4);
end
ylim(ax, [-0.05 1.05]);
xlabel(ax, 'Velocity (m/s)'); ylabel(ax, ['Relative height above bed, z/h ' P.dimless]);
legend(ax, compose('V%d', 1:8), 'Location', 'northwest', 'NumColumns', 2);
save_fig(fig, base);
end

function out = animate_3d(t, vel_c, prof, T2, zT2, P, base, t0, t1, max_frames)
% 3D animation of the reconstructed velocity field across the section:
%   u(y, z, t) = mean of the four Doppler velocities (t) x transverse shape s(y)
%                x vertical shape phi(z/h), both shapes from the 7 April survey.
% VISUALISATION ONLY: between the sensors and over the depth the field follows
% the 7 April shapes and is not independently validated (manuscript Section 4.3).
% Bars show the measured Doppler velocity of each sensor.
in = t >= t0 & t <= t1 & all(~isnan(vel_c), 2);
ti = t(in); vi = vel_c(in, :);
out = '';
if isempty(ti), warning('Animation skipped: no complete records in the period.'); return; end
sel = unique(round(linspace(1, numel(ti), min(max_frames, numel(ti)))));
ti = ti(sel); vi = vi(sel, :);

y   = linspace(0, P.B, 120);
s_y = pchip(P.y_v, prof, y) / mean(pchip(P.y_v, prof, P.y_s));   % mean 1 at the sensors
[zz, o] = sort(zT2);
phi = mean(T2 ./ mean(T2, 1), 2)';  phi = phi(o);                % u(z)/depth mean
z   = linspace(0, 1, 40);
phi_z = pchip(zz, phi, z);
zf = linspace(0, 1, 1001); [~, im] = min(abs(pchip(zz, phi, zf) - 1)); z_mean = zf(im);
[Y, Z] = meshgrid(y, z);
vmax = max(mean(vi, 2)) * max(s_y) * max(phi_z);
vmin = min(mean(vi, 2)) * min(s_y) * min(phi_z);

out = [base '.mp4'];
vw = VideoWriter(out, 'MPEG-4'); vw.FrameRate = 8; vw.Quality = 95; open(vw);
fig = figure('Units', 'centimeters', 'Position', [2 2 26 18], 'Color', 'w');
for k = 1:numel(ti)
    clf(fig); ax = axes(fig); hold(ax, 'on');
    U = mean(vi(k,:)) * phi_z' * s_y;
    surf(ax, Y, Z, U, 'EdgeColor', 'none', 'FaceAlpha', 0.85);
    colormap(ax, parula); caxis(ax, [vmin vmax]);
    cb = colorbar(ax); cb.Label.String = 'Reconstructed velocity (m/s)';
    for s = 1:4
        plot3(ax, [P.y_s(s) P.y_s(s)], [z_mean z_mean], [0 vi(k,s)], '-', 'Color', P.col(s,:), 'LineWidth', 2.5);
        plot3(ax, P.y_s(s), z_mean, vi(k,s), 'o', 'MarkerFaceColor', P.col(s,:), 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
        text(ax, P.y_s(s), z_mean, vi(k,s) + 0.12, sprintf('D%d %.2f', s, vi(k,s)), ...
             'Color', P.col(s,:), 'HorizontalAlignment', 'center', 'FontSize', P.fs - 2);
    end
    xlim(ax, [0 P.B]); ylim(ax, [0 1]); zlim(ax, [0 vmax * 1.1]);
    xlabel(ax, 'Transverse distance y (m)');
    ylabel(ax, ['Relative height above bed z/h ' P.dimless]);
    zlabel(ax, 'Velocity (m/s)');
    view(ax, -118, 22); grid(ax, 'on');
    title(ax, {sprintf('%s   four-sensor mean %.2f m/s', datestr(ti(k), 'dd mmm yyyy HH:MM'), mean(vi(k,:))), ...
               'Visualisation: 7 Apr 2025 transverse and vertical shapes; bars = measured Doppler'}, ...
          'FontSize', P.fs - 2);
    drawnow;
    if k == 1, exportgraphics(fig, [base '_first_frame.png'], 'Resolution', 300); end
    writeVideo(vw, getframe(fig));
end
close(vw); close(fig);
fprintf('3D animation saved: %s (%d frames)\n', out, numel(ti));
end
