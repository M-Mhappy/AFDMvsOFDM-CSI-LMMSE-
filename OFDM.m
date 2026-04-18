function rxBits = OFDM(txBits, N, Lcp, snrDb, delays, dopplers, gains, codingMode)
% OFDM.m
% =========================================================================
% 功能：
%   在给定信道下仿真 OFDM 系统，并使用理想 CSI + LMMSE 均衡。
%
% 支持两种模式：
%   codingMode = 1 : 无编码
%   codingMode = 2 : 卷积编码 + 块交织 + QPSK + 解交织 + Viterbi
%
% 输入：
%   txBits     : 信息比特流
%   N          : 子载波数
%   Lcp        : CP 长度
%   snrDb      : 信噪比（dB）
%   delays     : 信道时延
%   dopplers   : 信道多普勒
%   gains      : 信道复增益
%   codingMode : 编码模式
%
% 输出：
%   rxBits     : 接收比特流（长度与 txBits 一致）
% =========================================================================

txBits = txBits(:);
codingMode = double(codingMode);

if ~ismember(codingMode, [1, 2])
    error('OFDM: codingMode 必须为 1（无编码）或 2（有编码）。');
end

if Lcp < 0 || Lcp > N
    error('OFDM: CP 长度 Lcp 必须满足 0 <= Lcp <= N。');
end

% 卷积码参数
trellis = poly2trellis(7, [171 133]);
mem = log2(trellis.numStates);    % 约束记忆长度 = 6

% 检查输入比特长度
if codingMode == 1
    expectedLen = 2 * N;
else
    expectedLen = N - mem;        % 122，编码后正好变为 256 bit
end

if numel(txBits) ~= expectedLen
    error('OFDM: 输入比特长度应为 %d，但当前长度为 %d。', expectedLen, numel(txBits));
end

% ----------------------------
% 1. 发射端比特处理
% ----------------------------
if codingMode == 2
    modBits = convInterleaveEncode(txBits, trellis, mem);
else
    modBits = txBits;
end

if numel(modBits) ~= 2 * N
    error('OFDM: 调制比特长度必须等于 2N。当前长度 = %d, 2N = %d。', numel(modBits), 2*N);
end

% ----------------------------
% 2. QPSK 调制
% ----------------------------
x = qammod(modBits, 4, ...
    'InputType', 'bit', ...
    'UnitAveragePower', true);

% ----------------------------
% 3. OFDM 发射端：IFFT
% ----------------------------
F = dftmtx(N) / sqrt(N);
sTime = F' * x;   % 时域 OFDM 符号

% ----------------------------
% 4. 添加 CP
% ----------------------------
if Lcp == 0
    tx = sTime;
else
    tx = [sTime(end-Lcp+1:end); sTime];
end

% ----------------------------
% 5. 通过双选择性信道
% ----------------------------
[rxNoiseless, G] = channel(tx, delays, dopplers, gains, N);

% ----------------------------
% 6. 加 AWGN
% ----------------------------
sigma2 = 10^(-snrDb/10);
noise = sqrt(sigma2/2) * (randn(size(rxNoiseless)) + 1j*randn(size(rxNoiseless)));
rx = rxNoiseless + noise;

% ----------------------------
% 7. 去 CP
% ----------------------------
if Lcp == 0
    r = rx;
    Rcp = eye(N);
    Pcp = eye(N);
else
    r = rx(Lcp+1 : Lcp+N);
    Rcp = [zeros(N, Lcp), eye(N)];

    Pcp = zeros(N + Lcp, N);
    Pcp(1:Lcp, N-Lcp+1:N) = eye(Lcp);
    Pcp(Lcp+1:end, :) = eye(N);
end

% ----------------------------
% 8. FFT 到频域
% ----------------------------
y = F * r;

% ----------------------------
% 9. 等效信道矩阵
% ----------------------------
if Lcp == 0
    Heff = F * G * F';
else
    Heff = F * Rcp * G * Pcp * F';
end

% ----------------------------
% 10. LMMSE 均衡
% ----------------------------
xHat = (Heff' * Heff + sigma2 * eye(N)) \ (Heff' * y);

% ----------------------------
% 11. QPSK 解调
% ----------------------------
rxModBits = qamdemod(xHat, 4, ...
    'OutputType', 'bit', ...
    'UnitAveragePower', true);

% ----------------------------
% 12. 若有编码，则解交织 + Viterbi 译码
% ----------------------------
if codingMode == 2
    rxBits = convInterleaveDecode(rxModBits, trellis, mem, expectedLen);
else
    rxBits = rxModBits(:);
end

end

% =========================================================================
% 局部辅助函数：卷积编码 + 交织
% =========================================================================
function codedBits = convInterleaveEncode(infoBits, trellis, mem)
    infoBits = infoBits(:);

    % 终止卷积码：补 6 个尾比特，使编码器回到零状态
    terminatedBits = [infoBits; zeros(mem, 1)];

    % 卷积编码（rate=1/2）
    codedBits = convenc(terminatedBits, trellis);

    % 简单块交织
    nRows = chooseInterleaverRows(numel(codedBits));
    codedBits = blockInterleave(codedBits, nRows);
end

% =========================================================================
% 局部辅助函数：解交织 + Viterbi 译码
% =========================================================================
function infoBitsHat = convInterleaveDecode(rxCodedBits, trellis, mem, infoLen)
    rxCodedBits = rxCodedBits(:);

    % 解交织
    nRows = chooseInterleaverRows(numel(rxCodedBits));
    rxCodedBits = blockDeinterleave(rxCodedBits, nRows);

    % Viterbi 译码（硬判决）
    tblen = 5 * mem;
    decodedBits = vitdec(rxCodedBits, trellis, tblen, 'trunc', 'hard');
    decodedBits = decodedBits(:);

    % 取前 infoLen 个比特作为信息比特
    if numel(decodedBits) < infoLen
        decodedBits(end+1:infoLen) = 0;
    end

    infoBitsHat = decodedBits(1:infoLen);
end

% =========================================================================
% 局部辅助函数：块交织
% =========================================================================
function y = blockInterleave(x, nRows)
    x = x(:);
    nCols = numel(x) / nRows;
    mat = reshape(x, nRows, nCols);
    y = mat.';
    y = y(:);
end

% =========================================================================
% 局部辅助函数：块解交织
% =========================================================================
function x = blockDeinterleave(y, nRows)
    y = y(:);
    nCols = numel(y) / nRows;
    mat = reshape(y, nCols, nRows).';
    x = mat(:);
end

% =========================================================================
% 局部辅助函数：自动选择交织矩阵行数
% =========================================================================
function nRows = chooseInterleaverRows(n)
    nRows = floor(sqrt(n));
    while nRows > 1 && mod(n, nRows) ~= 0
        nRows = nRows - 1;
    end
end