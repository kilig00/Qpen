%% M02 (Murtugudde 2002) Qpen 批量计算 — 逐日 Chl-a + 逐日 PAR + 逐日 MLD
%  按指定的起止日期批量处理：Chl-a / PAR / MLD 均用逐日数据。
%  起止日期可精确到日，并且均包含在处理范围内；支持跨月、跨年和闰年。
%  使用保留日期偏移的昼间区间对逐日 PAR 进行小时积分：
%   0) M02 算法等效 SW 范围辐照度换算：逐日 PAR 乘 M02_PAR_SCALE = 1.0417。
%   1) 日权重分割到每小时：Y(h)=96.5*cosd(SZA_h)-2.7（昼间），
%      PAR_hr(h) = PAR_corr / ΣY · Y(h)。
%   2) 海气界面透射 SZA 校正：每小时 PAR 乘 T(SZA_h)（M02 用 PAR 400-700nm 量子透射率）。
%   3) M02 单指数衰减到 MLD：×exp(-ka·mld)，ka = 0.027 + 0.0518·Chl^0.428。
%   4) 逐小时结果积分（求和）得到当日 Qpen。
%
%  输出：逐月 NC 文件 <outDir>/<YYYY>/<YYYYMM>Qpen_M02_mld.nc
%        变量 Qpen_MLD [nlat x nlon x nday]
%
%  结构参考 02Qpen_O03_batch/main_Qpen_O03.m（年/月/日循环 + 日志 + 断点续算）。

clc; clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));
qpPaths = qpen_setup();

%% ================== 参数设置 ==================
startDate = datetime(2023, 1, 1);    % 开始日期（包含当天）
endDate   = datetime(2023, 2, 28);  % 结束日期（包含当天）
blockSize = 360;

if ~isscalar(startDate) || ~isscalar(endDate) || isnat(startDate) || isnat(endDate)
    error('startDate 和 endDate 必须是有效的单个 datetime 日期。');
end
if startDate > endDate
    error('开始日期 %s 晚于结束日期 %s。', ...
        datestr(startDate, 'yyyy-mm-dd'), datestr(endDate, 'yyyy-mm-dd'));
end
years = year(startDate):year(endDate);

outDir = fullfile(qpPaths.out, 'Qpen_M02');
if ~isfolder(outDir), mkdir(outDir); end

% M02 算法等效 SW 范围辐照度换算系数（仅 M02，在海气界面透射之前）
M02_PAR_SCALE = 1.0417;

% M02 衰减系数参数 ka = kw + kc·Chl^xpow
kw = 0.027; kc = 0.0518; xpow = 0.428;

%% ================== 加载经纬度网格（只加载一次） ==================
[lon, lat] = qpen_grid(qpPaths.grid);
[nlat, nlon] = size(lat);
nBlock = ceil(nlat / blockSize);
tm_all = double(lon / 15);

%% ================== 海气界面透射（只加载一次） ==================
%  M02 用 PAR 400-700nm 量子透射率 PAR_Ed(z=0)/PAR_Ed(air)，晴空、Chl=0.5、风速块 szaTransWs。
szaTransWs      = 0;   % 风速块 (m/s)，可选 0/2/5/10/15
szaTransFilePAR = qpPaths.transmission;
[szaM02_deg, szaM02_T] = load_sza_transmittance(szaTransFilePAR, szaTransWs, 'PAR');

%% ================== 年份循环 ==================
fprintf('M02 Qpen 日期范围: %s 至 %s（包含首尾日）\n', ...
    datestr(startDate, 'yyyy-mm-dd'), datestr(endDate, 'yyyy-mm-dd'));

for iy = 1:numel(years)
    procYear = years(iy);

    % 将总日期范围裁剪到当前年份
    yearStart = max(startDate, datetime(procYear, 1, 1));
    yearEnd   = min(endDate,   datetime(procYear, 12, 31));

    %% --- 日志 ---
    logFile = fullfile(outDir, sprintf('Qpen_M02_daily_%d.log', procYear));
    fid = fopen(logFile, 'a');
    fprintf(fid, '===== M02 Daily Qpen — Year %d =====\n', procYear);
    fprintf(fid, 'Requested dates: %s to %s (inclusive)\n', ...
        datestr(yearStart, 'yyyy-mm-dd'), datestr(yearEnd, 'yyyy-mm-dd'));
    fprintf(fid, 'Start: %s | blockSize=%d | PAR_SCALE=%.4f\n\n', ...
        datestr(now), blockSize, M02_PAR_SCALE);

    %% --- MLD 文件（整年一个文件，按 doy 读取） ---
    mldFile = fullfile(qpPaths.mld, sprintf([ ...
        'cmems_mod_glo_phy_my_0.083deg_P1D-m_mlotst_' ...
        '180.00W-179.92E_80.00S-90.00N_%d-01-01-%d-12-31.nc'], procYear, procYear));
    if ~isfile(mldFile)
        fprintf('警告: MLD 文件不存在，跳过 %d 年\n', procYear);
        fprintf(fid, 'MLD file missing, skip year\n');
        fclose(fid); continue
    end
    try
        lon_mld = ncread(mldFile, 'longitude');
        lat_mld = ncread(mldFile, 'latitude');
    catch ME
        fprintf('警告: MLD 文件损坏/非NC格式，跳过 %d 年: %s\n', procYear, mldFile);
        fprintf(fid, 'MLD file corrupt (%s), skip year: %s\n', ME.identifier, mldFile);
        fclose(fid); continue
    end

    %% --- 日期设置 ---
    isLeap = (mod(procYear,400)==0) || (mod(procYear,4)==0 && mod(procYear,100)~=0);
    if isLeap
        monthDays = [31 29 31 30 31 30 31 31 30 31 30 31];
    else
        monthDays = [31 28 31 30 31 30 31 31 30 31 30 31];
    end
    dateArray = datetime(procYear,1,1):datetime(procYear,12,31);
    dateStrs  = datestr(dateArray, 'yyyymmdd');
    startMonth = month(yearStart);
    endMonth   = month(yearEnd);
    nRequested = numel(yearStart:yearEnd);

    yearDir = fullfile(outDir, num2str(procYear));
    if ~isfolder(yearDir), mkdir(yearDir); end

    t_year   = tic;
    dayTotal = 0;

    fprintf('\n========== %d 年 M02 Daily Qpen (%s 至 %s, %d 天, %d 块) ==========\n', ...
        procYear, datestr(yearStart, 'yyyy-mm-dd'), datestr(yearEnd, 'yyyy-mm-dd'), ...
        nRequested, nBlock);

    %% --- 月循环 ---
    for jm = startMonth:endMonth
        monthStr = sprintf('%04d%02d', procYear, jm);
        nd = monthDays(jm);
        dayStart = 1;
        dayEnd   = nd;
        if jm == startMonth, dayStart = day(yearStart); end
        if jm == endMonth,   dayEnd   = day(yearEnd);   end
        nRequestedMonth = dayEnd - dayStart + 1;
        rangeStart = datetime(procYear, jm, dayStart);
        rangeEnd   = datetime(procYear, jm, dayEnd);
        outFile = fullfile(yearDir, [monthStr, 'Qpen_M02_mld.nc']);

        if exist(outFile, 'file')
            fprintf('  Skip %s (exists)\n', monthStr);
            fprintf(fid, 'Skip %s (exists)\n', monthStr);
            continue
        end

        t_month    = tic;
        Qpen_month = nan(nlat, nlon, nd, 'single');
        doy_start  = sum(monthDays(1:jm-1)) + 1;
        dayOK      = 0;

        fprintf(fid, 'Month %s: requested %s to %s (%d days)\n', ...
            monthStr, datestr(rangeStart, 'yyyy-mm-dd'), ...
            datestr(rangeEnd, 'yyyy-mm-dd'), nRequestedMonth);

        for id = dayStart:dayEnd
            doy     = doy_start + id - 1;
            dateTag = dateStrs(doy, :);
            mo_proc = jm;
            da_proc = id;
            t_day   = tic;

            % --- 逐日 Chl-a ---
            chlaFile = fullfile(qpPaths.modis, 'chlor_a_daily', num2str(procYear), ...
                sprintf('AQUA_MODIS.%s.L3m.DAY.CHL.chlor_a.4km.nc', dateTag));
            if ~isfile(chlaFile)
                fprintf(2, '  警告: %s Chl-a 文件缺失，跳过: %s\n', dateTag, chlaFile);
                fprintf(fid, '  %s Chl-a missing, skipped\n', dateTag);
                continue
            end
            try
                chla_day = double(ncread(chlaFile, 'chlor_a'))';
            catch ME
                fprintf(2, '  警告: %s Chl-a 文件损坏/无法读取 (%s)，跳过: %s\n', ...
                    dateTag, ME.identifier, chlaFile);
                fprintf(fid, '  %s Chl-a corrupt (%s), skipped: %s\n', dateTag, ME.identifier, chlaFile);
                continue
            end
            chla_day(chla_day <= 0) = NaN;
            chl_valid = isfinite(chla_day);

            % M02 衰减系数 ka = kw + kc·Chl^xpow（基于当天 Chl-a）
            ka = kw + kc .* (chla_day .^ xpow);

            % --- 逐日 PAR ---
            parFile = fullfile(qpPaths.modis, 'PAR_daily', num2str(procYear), ...
                sprintf('AQUA_MODIS.%s.L3m.DAY.PAR.par.4km.nc', dateTag));
            if ~isfile(parFile)
                fprintf(2, '  警告: %s PAR 文件缺失，跳过: %s\n', dateTag, parFile);
                fprintf(fid, '  %s PAR missing, skipped\n', dateTag);
                continue
            end
            try
                par = double(ncread(parFile, 'par'))';
            catch ME
                fprintf(2, '  警告: %s PAR 文件损坏/无法读取 (%s)，跳过: %s\n', ...
                    dateTag, ME.identifier, parFile);
                fprintf(fid, '  %s PAR corrupt (%s), skipped: %s\n', dateTag, ME.identifier, parFile);
                continue
            end
            % M02 算法等效 SW 范围辐照度换算（在海气界面透射之前）
            par_corr = par .* M02_PAR_SCALE;

            % --- 逐日 MLD ---
            try
                mld_raw = ncread(mldFile, 'mlotst', [1 1 doy], [Inf Inf 1]);
            catch ME
                fprintf(2, '  警告: %s MLD 切片损坏/无法读取 (%s)，跳过: %s\n', ...
                    dateTag, ME.identifier, mldFile);
                fprintf(fid, '  %s MLD slice corrupt (%s), skipped\n', dateTag, ME.identifier);
                continue
            end
            mld = interp2(lon_mld, lat_mld, double(mld_raw)', lon, lat, 'cubic');
            mld(mld < 2) = NaN;

            % --- 日出日落（昼间窗口） ---
            date_dash = datestr(datetime(procYear,mo_proc,da_proc), 'yyyy-mm-dd');
            [srise, sset] = sunrise(lat, lon, 0, tm_all, date_dash);
            dayStart = datenum(date_dash, 'yyyy-mm-dd');
            riseHour = (srise - dayStart) * 24;
            setHour  = (sset  - dayStart) * 24;

            % --- 小时积分计算 Qpen（分块） ---
            Qpen_day = nan(nlat, nlon, 'single');
            for ib = 1:nBlock
                i1 = (ib-1)*blockSize + 1;
                i2 = min(ib*blockSize, nlat);

                lon_b = lon(i1:i2, :);
                lat_b = lat(i1:i2, :);
                tm_b  = tm_all(i1:i2, :);
                [sumY, sumYT] = qpen_par_daylight_sums(procYear, mo_proc, da_proc, ...
                    lon_b, lat_b, tm_b, riseHour(i1:i2, :), setHour(i1:i2, :), ...
                    szaM02_deg, szaM02_T);

                % M02 单指数衰减因子（与小时无关）
                ka_b  = ka(i1:i2, :);
                mld_b = mld(i1:i2, :);
                atten = exp(-ka_b .* mld_b);

                % 小时积分：PAR_corr / ΣY · Σ[Y·T] · M02衰减
                parc_b = par_corr(i1:i2, :);
                Q_b = parc_b ./ sumY .* sumYT .* atten;

                bad = ~isfinite(parc_b) | ~isfinite(mld_b) | ~chl_valid(i1:i2, :) ...
                    | (parc_b <= 0) | (mld_b <= 0);
                Q_b(bad) = NaN;

                Qpen_day(i1:i2, :) = single(Q_b);
            end
            Qpen_month(:,:,id) = Qpen_day;
            dayOK    = dayOK + 1;
            dayTotal = dayTotal + 1;

            elapsed = toc(t_day);
            fprintf('  %s done (%.1f s)\n', dateTag, elapsed);
            fprintf(fid, '  %s done (%.1f s)\n', dateTag, elapsed);
        end

        %% --- 保存月 NC ---
        if dayOK > 0
            if isfile(outFile), delete(outFile); end

            nccreate(outFile, 'Qpen_MLD', ...
                'Dimensions', {'lat', nlat, 'lon', nlon, 'time', nd}, ...
                'Datatype', 'single', 'FillValue', single(NaN), ...
                'DeflateLevel', 4);
            ncwrite(outFile, 'Qpen_MLD', Qpen_month);
            ncwriteatt(outFile, 'Qpen_MLD', 'long_name', ...
                'Penetrative shortwave radiation at MLD (Murtugudde 2002, daily Chl-a)');
            ncwriteatt(outFile, 'Qpen_MLD', 'units', 'mol m-2 day-1');
            ncwriteatt(outFile, 'Qpen_MLD', 'model', 'Murtugudde 2002 (M02)');

            ncwriteatt(outFile, '/', 'title', ...
                sprintf('M02 Qpen at MLD — %s (daily Chl-a)', monthStr));
            ncwriteatt(outFile, '/', 'year', int32(procYear));
            ncwriteatt(outFile, '/', 'month', int32(jm));
            ncwriteatt(outFile, '/', 'requested_start_date', ...
                datestr(rangeStart, 'yyyy-mm-dd'));
            ncwriteatt(outFile, '/', 'requested_end_date', ...
                datestr(rangeEnd, 'yyyy-mm-dd'));
            ncwriteatt(outFile, '/', 'time_index_note', ...
                'Qpen_MLD time index equals day of month; dates outside the requested range are NaN');
            ncwriteatt(outFile, '/', 'Chla_source', 'MODIS-Aqua L3 daily CHL chlor_a 4km');
            ncwriteatt(outFile, '/', 'PAR_source', 'MODIS-Aqua L3 daily PAR 4km');
            ncwriteatt(outFile, '/', 'MLD_source', 'CMEMS GLORYS12V1 daily mlotst');
            ncwriteatt(outFile, '/', 'method', ...
                'Hourly integral: M02 equivalent-SW irradiance scaling first, split daily PAR by Y(h)=96.5*cosd(SZA)-2.7, hourly T(SZA), M02 exp attenuation, sum over hours');
            ncwriteatt(outFile, '/', 'attenuation', ...
                'ka = 0.027 + 0.0518*Chl^0.428; Qpen ~ exp(-ka*mld)');
            ncwriteatt(outFile, '/', 'SZA_transmittance', ...
                'PAR 400-700nm quantum PAR_Ed(z=0)/PAR_Ed(air), clear sky, Chl=0.5');
            ncwriteatt(outFile, '/', 'band_scale', ...
                sprintf('M02 equivalent-SW irradiance scaling factor = %.3f (applied before transmittance)', M02_PAR_SCALE));
            ncwriteatt(outFile, '/', 'creation_date', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
            ncwriteatt(outFile, '/', 'daylight_weighting', 'local-hour overlap with continuous sunrise/sunset interval');
        end

        if dayOK > 0
            fprintf('  Month %s saved (%d/%d requested days, %.1f s)\n', ...
                monthStr, dayOK, nRequestedMonth, toc(t_month));
            fprintf(fid, '  Month %s saved (%d/%d requested days, %.1f s)\n\n', ...
                monthStr, dayOK, nRequestedMonth, toc(t_month));
        else
            fprintf(2, '  警告: Month %s 没有成功处理任何日期，未生成 NC 文件 (0/%d days, %.1f s)\n', ...
                monthStr, nRequestedMonth, toc(t_month));
            fprintf(fid, '  Month %s produced no output (0/%d requested days, %.1f s)\n\n', ...
                monthStr, nRequestedMonth, toc(t_month));
        end

        clear Qpen_month
    end

    elapsed_min = toc(t_year) / 60;
    fprintf('\nYear %d finished: %d/%d requested days, %.1f min\n', ...
        procYear, dayTotal, nRequested, elapsed_min);
    fprintf(fid, '\nYear %d finished: %d/%d requested days, %.1f min\n', ...
        procYear, dayTotal, nRequested, elapsed_min);
    fclose(fid);
end

fprintf('\n全部年份处理完毕。\n');
