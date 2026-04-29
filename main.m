%% main.m
% =========================================================================
% 功能：
%   运行 OFDM / AFDM 在三种场景下的 BER 对比仿真：
%   1) AWGN 信道（单径，无时延扩展，无多普勒）
%   2) 仅多径信道（有时延扩展，无多普勒）
%   3) 双选择性信道（有时延扩展且有多普勒）
%
%   编码模式：
%   1) 无编码模式（直接 QPSK）
%   2) 有编码模式（卷积编码 -> 块交织 -> QPSK -> 解调 -> 解交织 -> Viterbi）
%   - 当选择双选择性信道时，自动比较低/中/高三种多普勒场景
%   - 图标题中标注实际最大多普勒频移（Hz）
%   - AFDM 参数 c1 按文献公式动态设置
% =========================================================================

clear; clc; close all;
rng(2026);

fprintf('====================================================\n');
fprintf('   OFDM / AFDM 理想 CSI 仿真平台\n');
fprintf('====================================================\n');

%% ========== 1. 交互式菜单：场景选择 ==========
fprintf('\n请选择仿真场景：\n');
fprintf('  1: AWGN 信道（单径，无时延扩展，无多普勒）\n');
fprintf('  2: 仅多径信道（有时延扩展，无多普勒频移）\n');
fprintf('  3: 双选择性信道（有时延扩展且有多普勒频移）\n');

scenarioChoice = str2double(input('请输入场景编号 (1/2/3): ', 's'));
while ~ismember(scenarioChoice, [1, 2, 3])
    scenarioChoice = str2double(input('输入无效，请重新输入场景编号 (1/2/3): ', 's'));
end

%% ========== 2. 交互式菜单：编码模式选择 ==========
fprintf('\n请选择编码模式：\n');
fprintf('  1: 无编码模式（直接 QPSK）\n');
fprintf('  2: 有编码模式（卷积编码 -> 交织 -> QPSK -> 解交织 -> Viterbi）\n');

codingChoice = str2double(input('请输入编码模式编号 (1/2): ', 's'));
while ~ismember(codingChoice, [1, 2])
    codingChoice = str2double(input('输入无效，请重新输入编码模式编号 (1/2): ', 's'));
end

%% ========== 3. 基本仿真参数 ==========
N = 128;                  % 子载波数 / AFDM 数据长度
Lcp = 4;                  % CP / CPP 长度
snrVec = 0:2:20;          % SNR 扫描范围
numFrame = 2000;          % 每个 SNR 点的蒙特卡洛帧数

% AFDM 参数（非双选择性场景下可用固定值）
c2 = 1/(2*N);
defaultC1 = 0.022966;

% 卷积码参数
trellis = poly2trellis(7, [171 133]);
mem = log2(trellis.numStates);  % 约束记忆长度 = 6

% QPSK 每帧信息比特数
if codingChoice == 1
    bitsPerFrame = 2 * N;
    codingName = '无编码';
else
    % 终止卷积编码后，长度正好映射成 2N 个 QPSK bit
    bitsPerFrame = N - mem;   % 128 - 6 = 122
    codingName = '卷积编码 + 交织 + Viterbi';
end

%% ========== 4. 场景参数配置 ==========
switch scenarioChoice
    case 1
        scenarioName = 'AWGN 信道';
        delays = 0;
        dopplers = 0;
        fixedGains = true;   % 单径单位增益

    case 2
        scenarioName = '仅多径信道';
        delays = [0 2 4];
        dopplers = [0 0 0];
        fixedGains = false;

    case 3
        scenarioName = '双选择性信道';
        delays = [0 2 4];
        fixedGains = false;
end

fprintf('\n====================================================\n');
fprintf('场景      : %s\n', scenarioName);
fprintf('编码模式  : %s\n', codingName);
fprintf('N         : %d\n', N);
fprintf('Lcp       : %d\n', Lcp);
fprintf('SNR       : %s dB\n', mat2str(snrVec));
fprintf('帧数/SNR  : %d\n', numFrame);
fprintf('====================================================\n');

if codingChoice == 2
    fprintf('编码模式下每帧信息比特数 = %d（编码后正好映射为 2N = %d 个 QPSK 比特）\n', ...
        bitsPerFrame, 2*N);
end

%% ========== 5. 仿真与绘图 ==========
if scenarioChoice ~= 3
    % ---------------------------------------------------------
    % 场景 1/2：单一场景仿真
    % ---------------------------------------------------------
    if scenarioChoice == 1
        c1 = defaultC1;
    else
        c1 = defaultC1;
    end

    [berOfdm, berAfdm] = simulateOneCase( ...
        scenarioChoice, N, Lcp, snrVec, numFrame, bitsPerFrame, ...
        delays, dopplers, fixedGains, codingChoice, trellis, mem, c1, c2);

    figure('Color', 'w', 'Position', [100 100 900 550]);
    semilogy(snrVec, berOfdm, 'o-', 'LineWidth', 1.8, 'MarkerSize', 7); hold on;
    semilogy(snrVec, berAfdm, 's-', 'LineWidth', 1.8, 'MarkerSize', 7);
    grid on;
    xlabel('SNR / dB');
    ylabel('BER');
    legend('OFDM + (理想CSI)LMMSE', 'AFDM + (理想CSI)LMMSE', 'Location', 'southwest');
    title(sprintf('%s | %s', scenarioName, codingName));
    ylim([1e-5 1]);

else
    % ---------------------------------------------------------
    % 场景 3：低 / 中 / 高三种多普勒场景对比
    % ---------------------------------------------------------
    % 这里用“实际最大多普勒频移”来组织图标题，单位 Hz
    % 你可以按论文需要自行修改这三个值
    deltaF = 15e3;  % 子载波间隔（Hz），用于将实际 Doppler 转为归一化 Doppler
    fDmaxList = [100, 300, 600];     % 低 / 中 / 高 实际最大多普勒（Hz）
    dopplerLabels = {'低多普勒', '中多普勒', '高多普勒'};

    % 多普勒路径相对系数：确保最大路径达到最大多普勒
    % 你也可以按论文场景改成别的分布
    dopplerRatio = [0, 0.6, 1.0];

    k_v = 1;  % 应对分数多普勒，文献常取 1

    berOfdmAll = zeros(numel(fDmaxList), numel(snrVec));
    berAfdmAll = zeros(numel(fDmaxList), numel(snrVec));

    figure('Color', 'w', 'Position', [100 100 1300 420]);
    tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    for sc = 1:numel(fDmaxList)
        fDmaxHz = fDmaxList(sc);
        nuMax = fDmaxHz / deltaF;   % 归一化最大多普勒

        % 文献公式中的 max_Doppler 这里按离散阶数近似处理
        % 如果你的论文定义不同，可在这里改成 round(nuMax) 或其他形式
        %maxDoppler = max(1, ceil(nuMax));
        maxDoppler = round(nuMax*N);
        % 按文献推荐公式动态设置 c1
        c1 = (2 * (maxDoppler + k_v) + 1) / (2 * N);

        % 当前多普勒场景下的各径多普勒
        dopplers = dopplerRatio * nuMax;

        fprintf('\n----------------------------------------------------\n');
        fprintf('%s 场景：\n', dopplerLabels{sc});
        fprintf('  实际最大多普勒频移 fD,max = %.1f Hz\n', fDmaxHz);
        fprintf('  归一化最大多普勒 nuMax = %.6f\n', nuMax);
        fprintf('  c1 = %.6f (k_v = %d)\n', c1, k_v);
        fprintf('  dopplers = [%s]\n', num2str(dopplers, '%.6f '));
        fprintf('----------------------------------------------------\n');

        [berOfdm, berAfdm] = simulateOneCase( ...
            scenarioChoice, N, Lcp, snrVec, numFrame, bitsPerFrame, ...
            delays, dopplers, fixedGains, codingChoice, trellis, mem, c1, c2);

        berOfdmAll(sc, :) = berOfdm;
        berAfdmAll(sc, :) = berAfdm;

        nexttile;
        semilogy(snrVec, berOfdm, 'o-', 'LineWidth', 1.6, 'MarkerSize', 5); hold on;
        semilogy(snrVec, berAfdm, 's-', 'LineWidth', 1.6, 'MarkerSize', 5);
        grid on;
        xlabel('SNR / dB');
        ylabel('BER');
        title(sprintf('%s | f_{D,max} = %.0f Hz', dopplerLabels{sc}, fDmaxHz));
        legend('OFDM +(理想CSI） LMMSE', 'AFDM + (理想CSI）LMMSE', 'Location', 'southwest');
        ylim([1e-5 1]);

        % 辅助标注：显示动态 c1
        text(0.05, 0.12, sprintf('c1 = %.4g', c1), ...
            'Units', 'normalized', 'FontSize', 9, 'Color', [0.2 0.2 0.2]);

        text(0.05, 0.20, sprintf('\\nu_{max} = %.4g', nuMax), ...
            'Units', 'normalized', 'FontSize', 9, 'Color', [0.2 0.2 0.2]);

        hold off;
    end

    sgtitle(sprintf('%s | %s | 不同实际最大多普勒频移下的 BER 对比', ...
        scenarioName, codingName));
end

fprintf('\n仿真结束。\n');

%% ========================================================================
% 局部函数：单场景 BER 仿真
% ========================================================================
function [berOfdm, berAfdm] = simulateOneCase( ...
    scenarioChoice, N, Lcp, snrVec, numFrame, bitsPerFrame, ...
    delays, dopplers, fixedGains, codingChoice, trellis, mem, c1, c2)

    berOfdm = zeros(size(snrVec));
    berAfdm = zeros(size(snrVec));

    for is = 1:numel(snrVec)
        snrDb = snrVec(is);

        errOfdm = 0;
        errAfdm = 0;
        totalBits = 0;

        for frm = 1:numFrame
            txBits = randi([0 1], bitsPerFrame, 1);

            % 信道增益
            if fixedGains
                gains = 1;
            else
                P = numel(delays);
                gains = (randn(P,1) + 1j*randn(P,1)) / sqrt(2*P);
            end

            % OFDM
            rxBitsOfdm = OFDM(txBits, N, Lcp, snrDb, delays, dopplers, gains, codingChoice);

            % AFDM
            rxBitsAfdm = AFDM(txBits, N, Lcp, snrDb, delays, dopplers, gains, codingChoice, c1, c2);

            % 统计误比特
            errOfdm = errOfdm + nnz(txBits ~= rxBitsOfdm);
            errAfdm = errAfdm + nnz(txBits ~= rxBitsAfdm);
            totalBits = totalBits + numel(txBits);
        end

        berOfdm(is) = errOfdm / totalBits;
        berAfdm(is) = errAfdm / totalBits;

        fprintf('SNR = %2d dB | OFDM BER = %.4e | AFDM BER = %.4e\n', ...
            snrDb, berOfdm(is), berAfdm(is));
    end
end