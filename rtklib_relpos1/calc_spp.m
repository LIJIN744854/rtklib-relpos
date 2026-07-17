% calc_spp.m — 无GUI的SPP坐标计算，用于获取基站/流动站近似坐标
% 用法: 修改下面的 nav_file 和 obs_file 路径，然后运行
% 结果保存在 sol(end).rr 中，运行完在命令窗口查看

function calc_spp
close all; clear all; clc;

% ========== 修改这里为你想要计算的数据文件 ==========
nav_file = 'E:\wode\rtklib_relpos\data2\20220602\BASE1 - 副本.nav';
obs_file = 'E:\wode\rtklib_relpos\data2\20220602\ROVER1 - 副本.obs';
% ==================================================

% 初始化全局常量
global CLIGHT FREQ1 FREQ2 RE_WGS84 FE_WGS84 OMGE EphDat HeadODat ObsODat
CLIGHT = 299792458;
FREQ1 = 1.57542E+9;
FREQ2 = 1.22760E+9;
RE_WGS84 = 6378137.0;
FE_WGS84 = 1.0/298.257223563;
OMGE = 7.2921151467E-5;

% 读星历文件（无GUI版）
fprintf('读取星历文件: %s\n', nav_file);
EphDat = ReadGpsData_nogui(nav_file);
fprintf('星历记录数: %d\n', size(EphDat, 2));

% 读观测文件（无GUI版）
fprintf('读取观测文件: %s\n', obs_file);
[HeadODat, ObsODat] = ReadObsData_nogui(obs_file);
fprintf('基准站近似坐标: %.4f %.4f %.4f\n', HeadODat.ApproXYZ);
fprintf('观测历元数: %d\n', size(ObsODat, 2));

N = size(EphDat, 2);
epochNUM = size(ObsODat, 2);
sol = struct;

sol_arr = struct('time', {}, 'dtr', {}, 'rr', {}, 'age', {}, 'ratio', {});
last_rr = [0 0 0];

for k = 1:epochNUM
    tr = ObsODat(k).TimeOEp;
    Snum = ObsODat(k).SatSum;
    if Snum < 4
        sol_arr(k).rr = last_rr;
        sol_arr(k).time = [0 0];
        sol_arr(k).dtr = 0;
        sol_arr(k).age = 0;
        sol_arr(k).ratio = 0;
        continue;
    end
    Code = ObsODat(k).SatCode;
    R = ObsODat(k).Obs_RangeC1;

    time = epoch2time(tr(1), tr(2), tr(3), tr(4), tr(5), tr(6));
    tJD = TimetoJD(tr(1), tr(2), tr(3), tr(4), tr(5), tr(6));

    % 卫星位置计算
    [rs, dts, vare] = satposs(time, tJD, ObsODat(k), Snum, EphDat, R, N);

    % 接收机位置估计
    [sol_k, ok] = estpos_safe(time, last_rr, rs, dts, Snum, R, Code, vare, EphDat);

    if ok
        last_rr = sol_k.rr;
        sol_arr(k) = sol_k;
    else
        sol_arr(k).rr = last_rr;
        sol_arr(k).time = [0 0];
        sol_arr(k).dtr = 0;
        sol_arr(k).age = 0;
        sol_arr(k).ratio = 0;
    end

    if mod(k, 100) == 0
        fprintf('历元 %d/%d, SPP坐标: %12.4f %12.4f %12.4f\n', ...
            k, epochNUM, sol_arr(k).rr(1), sol_arr(k).rr(2), sol_arr(k).rr(3));
    end
end

fprintf('\n========== 最终SPP结果 ==========\n');
fprintf('最后历元坐标 (ECEF XYZ):\n');
fprintf('X = %.4f\n', sol_arr(end).rr(1));
fprintf('Y = %.4f\n', sol_arr(end).rr(2));
fprintf('Z = %.4f\n', sol_arr(end).rr(3));

% 计算所有历元的平均值（更稳定）
all_rr = zeros(epochNUM, 3);
valid_count = 0;
for k = 1:epochNUM
    if ~isempty(sol_arr(k).rr) && any(sol_arr(k).rr ~= 0)
        valid_count = valid_count + 1;
        all_rr(valid_count, :) = sol_arr(k).rr;
    end
end
if valid_count > 0
    mean_rr = mean(all_rr(1:valid_count, :));
    fprintf('\n所有历元平均坐标 (ECEF XYZ):\n');
    fprintf('X = %.4f\n', mean_rr(1));
    fprintf('Y = %.4f\n', mean_rr(2));
    fprintf('Z = %.4f\n', mean_rr(3));

    % 转大地坐标
    pos = ecef2pos(mean_rr);
    fprintf('\n大地坐标 (纬度 经度 高程):\n');
    fprintf('lat = %.8f deg\n', pos(1) * 180/pi);
    fprintf('lon = %.8f deg\n', pos(2) * 180/pi);
    fprintf('hgt = %.4f m\n', pos(3));
end
fprintf('================================\n');
end

% ====== 无GUI版读星历（复制ReadGpsData逻辑） ======
function EphDat = ReadGpsData_nogui(filepath)
EphDat = struct;
fid1 = fopen(filepath, 'rt');
if fid1 == -1
    error('无法打开星历文件: %s', filepath);
end
% 跳过文件头
while 1
    temp = fgets(fid1);
    header = findstr(temp, 'END OF HEADER');
    if ~isempty(header)
        break;
    end
end
i = 1;
while 1
    temp = fgets(fid1);
    if temp == -1
        break;
    end
    EphDat(i).PRN = str2num(temp(1:2));
    year = str2num(temp(4:5));
    EphDat(i).toc = TimetoJD(year, str2num(temp(7:8)), str2num(temp(10:11)), str2num(temp(13:14)), str2num(temp(16:17)), str2num(temp(19:22)));
    EphDat(i).tocG = epoch2time(year, str2num(temp(7:8)), str2num(temp(10:11)), str2num(temp(13:14)), str2num(temp(16:17)), str2num(temp(19:22)));
    EphDat(i).a0 = str2num(temp(23:41));
    EphDat(i).a1 = str2num(temp(42:60));
    EphDat(i).a2 = str2num(temp(61:79));
    temp = fgets(fid1);
    EphDat(i).idoe = str2num(temp(4:22));
    EphDat(i).Crs = str2num(temp(23:41));
    EphDat(i).dn = str2num(temp(42:60));
    EphDat(i).M0 = str2num(temp(61:79));
    temp = fgets(fid1);
    EphDat(i).Cuc = str2num(temp(4:22));
    EphDat(i).e = str2num(temp(23:41));
    EphDat(i).Cus = str2num(temp(42:60));
    EphDat(i).sqa = str2num(temp(61:79));
    temp = fgets(fid1);
    EphDat(i).toes = str2num(temp(4:22));
    EphDat(i).Cic = str2num(temp(23:41));
    EphDat(i).omg0 = str2num(temp(42:60));
    EphDat(i).Cis = str2num(temp(61:79));
    temp = fgets(fid1);
    EphDat(i).i0 = str2num(temp(4:22));
    EphDat(i).Crc = str2num(temp(23:41));
    EphDat(i).w = str2num(temp(42:60));
    EphDat(i).omg = str2num(temp(61:79));
    temp = fgets(fid1);
    EphDat(i).iDot = str2num(temp(4:22));
    EphDat(i).cflgl2 = str2num(temp(23:41));
    EphDat(i).weekno = str2num(temp(42:60));
    EphDat(i).pflgl2 = str2num(temp(61:79));
    EphDat(i).toe = EphDat(i).tocG;
    temp = fgets(fid1);
    EphDat(i).svacc = uraindex(str2num(temp(4:22)));
    EphDat(i).svhlth = str2num(temp(23:41));
    EphDat(i).tgd = str2num(temp(42:60));
    EphDat(i).aodc = str2num(temp(61:79));
    temp = fgets(fid1);
    EphDat(i).ttm = str2num(temp(4:22));
    if i ~= 1
        for k = i-1:i
            if EphDat(i-1).PRN ~= EphDat(i).PRN
                break;
            elseif abs(EphDat(i-1).toc - EphDat(i).toc) < 0.001
                i = i - 1;
            end
        end
    end
    i = i + 1;
end
fclose(fid1);
end

function a = uraindex(value)
ura_eph = [2.4, 3.4, 4.85, 6.85, 9.65, 13.65, 24.0, 48.0, 96.0, 192.0, 384.0, 768.0, 1536.0, 3072.0, 6144.0, 0.0];
for i = 1:15
    if ura_eph(i) >= value
        a = i;
        break;
    end
end
end

% ====== 无GUI版读观测文件（复制ReadObsData逻辑） ======
function [HeadODat, ObsODat] = ReadObsData_nogui(filepath)
fid1 = fopen(filepath, 'rt');
if fid1 == -1
    error('无法打开观测文件: %s', filepath);
end
% 读文件头
t = 0;
while t < 100
    s = fgets(fid1);
    t = t + 1;
    L = size(s, 2);
    if L < 81
        s(L+1:81) = ' ';
    end
    instrS = s(61:81);
    if strncmp(instrS, 'APPROX POSITION XYZ', 19)
        HeadODat.ApproXYZ = zeros(1, 3);
        HeadODat.ApproXYZ(1, 1) = str2num(s(1:14));
        HeadODat.ApproXYZ(1, 2) = str2num(s(15:28));
        HeadODat.ApproXYZ(1, 3) = str2num(s(29:42));
    elseif strncmp(instrS, 'TIME OF FIRST OBS', 17)
        year = str2num(s(1:6)); month = str2num(s(7:12)); day = str2num(s(13:18));
        hour = str2num(s(19:24)); minute = str2num(s(25:30)); second = str2num(s(31:42));
        HeadODat.TimeStart = [year, month, day, hour, minute, second];
    elseif strncmp(instrS, '# / TYPES OF OBSERV', 19)
        HeadODat.SumOType = str2num(s(1:6));
        HeadODat.SumOO = ones(1, HeadODat.SumOType) * -1;
        for k = 1:HeadODat.SumOType
            f = s(k*6+5:k*6+6);
            if strcmp(f, 'L1')
                HeadODat.SumOO(1, k) = 0;
            elseif strcmp(f, 'L2')
                HeadODat.SumOO(1, k) = 1;
            elseif strcmp(f, 'C1')
                HeadODat.SumOO(1, k) = 2;
            elseif strcmp(f, 'P1')
                HeadODat.SumOO(1, k) = 3;
            elseif strcmp(f, 'P2')
                HeadODat.SumOO(1, k) = 4;
            elseif strcmp(f, 'D1')
                HeadODat.SumOO(1, k) = 5;
            elseif strcmp(f, 'D2')
                HeadODat.SumOO(1, k) = 6;
            end
        end
    elseif strncmp(instrS, 'END OF HEADER', 13)
        break;
    end
end

% 读观测数据
t = 0;
while ~feof(fid1)
    s = fgets(fid1);
    t = t + 1;
    year = str2num(s(1:3)); month = str2num(s(4:6)); day = str2num(s(7:9));
    hour = str2num(s(10:12)); minute = str2num(s(13:15)); second = str2num(s(16:26));
    ObsODat(t).TimeOEp = [year, month, day, hour, minute, second];
    ObsODat(t).SatSum = str2num(s(30:32));
    ObsODat(t).SatCode = zeros(1, ObsODat(t).SatSum);
    ObsODat(t).Obs_FreL1 = zeros(1, ObsODat(t).SatSum);
    ObsODat(t).Obs_FreL2 = zeros(1, ObsODat(t).SatSum);
    ObsODat(t).Obs_RangeC1 = zeros(1, ObsODat(t).SatSum);
    ObsODat(t).Obs_RangeP1 = zeros(1, ObsODat(t).SatSum);
    ObsODat(t).Obs_RangeP2 = zeros(1, ObsODat(t).SatSum);
    ObsODat(t).LLI = zeros(1, ObsODat(t).SatSum);
    if ObsODat(t).SatSum <= 12
        for k = 1:ObsODat(t).SatSum
            f = s(31+k*3:32+k*3);
            ObsODat(t).SatCode(1, k) = str2num(f);
        end
    end
    if ObsODat(t).SatSum > 12
        for k = 1:12
            f = s(31+k*3:32+k*3);
            ObsODat(t).SatCode(1, k) = str2num(f);
        end
        s = fgets(fid1);
        for k = 1:ObsODat(t).SatSum-12
            f = s(31+k*3:32+k*3);
            ObsODat(t).SatCode(1, k+12) = str2num(f);
        end
    end
    for k = 1:ObsODat(t).SatSum
        s = fgets(fid1);
        if HeadODat.SumOType > 5
            sg = fgets(fid1);
            s = strcat(s, sg);
        end
        L = size(s, 2);
        if L < HeadODat.SumOType * 16
            s(L+1:HeadODat.SumOType*16) = ' ';
        end
        for j = 1:HeadODat.SumOType
            stemp = s(j*16-15:j*16-2);
            stempLLI = s(j*16);
            stemp = deblank(stemp);
            stempLLI = deblank(stempLLI);
            if isempty(stemp)
                continue;
            end
            if isempty(stempLLI)
                stempNumLLI = 0;
            else
                stempNumLLI = str2num(stempLLI);
            end
            stempNum = str2num(stemp);
            stempLength = size(stempNum, 2);
            if stempLength > 1
                stempNum = stempNum(1, 1);
            end
            if HeadODat.SumOO(1, j) == 0
                ObsODat(t).Obs_FreL1(1, k) = stempNum;
                ObsODat(t).LLI(1, k) = stempNumLLI;
            elseif HeadODat.SumOO(1, j) == 1
                ObsODat(t).Obs_FreL2(1, k) = stempNum;
            elseif HeadODat.SumOO(1, j) == 2
                ObsODat(t).Obs_RangeC1(1, k) = stempNum;
            elseif HeadODat.SumOO(1, j) == 3
                ObsODat(t).Obs_RangeP1(1, k) = stempNum;
            elseif HeadODat.SumOO(1, j) == 4
                ObsODat(t).Obs_RangeP2(1, k) = stempNum;
            end
        end
    end
end
fclose(fid1);
end

function [sol, ok] = estpos_safe(t, solkrr, rs, dts, Snum, R, Code, vare, EphDat)
global CLIGHT;
ok = false;
sol.time = [0 0];
sol.dtr = 0;
sol.rr = [0 0 0];
sol.age = 0;
sol.ratio = 0;

X = [solkrr(1); solkrr(2); solkrr(3); 0];

for i = 1:10
    try
        [v, var, nv, H] = PNTrescode(X, t, rs, dts, vare, Snum, R, Code, EphDat);
        if nv < 4
            return;
        end
        for j = 1:nv
            sig = sqrt(var(j));
            v(j) = v(j) / sig;
            H(j, :) = H(j, :) / sig;
        end
        v = v';
        dx = (H' * H)^-1 * H' * v;
        X = X + dx;
        if norm(dx) < 1E-4
            sol.time = timeadd(t, -X(4,1) / CLIGHT);
            sol.dtr = X(4);
            sol.rr = [X(1,1), X(2,1), X(3,1)];
            sol.age = 0;
            sol.ratio = 0;
            ok = true;
            return;
        end
    catch
        return;
    end
end
end
