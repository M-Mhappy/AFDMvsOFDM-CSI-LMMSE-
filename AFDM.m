function rxBits = AFDM(txBits, N, Lcpp, snrDb, delays, dopplers, gains, codingMode, c1, c2)
% AFDM.m
% =========================================================================
% 功能：
%   在给定信道下仿真 AFDM 系统，并使用理想 CSI + LMMSE 均衡。
%
% 支持两种模式：
%   codingMode = 1 : 无编码
%   codingMode = 2 : 卷积编码 + 块交织 + QPSK + 解交织 + Viterbi
%
% 输入：
%   txBits     : 信息比特流
%   N          : 子载波数
%   Lcpp       : CPP 长度
%   snrDb      : 信噪比（dB）
%   delays     : 信道时延
%   dopplers   : 信道多普勒
%   gains      : 信道复增益
%   codingMode : 编码模式
%   c1, c2     : AFDM 参数
%
% 输出：
%   rxBits     : 接收比特流（长度与 txBits 一致）
% =========================================================================

txBits = txBits(:);
codingMode = double(codingMode);

if ~ismember(codingMode, [1, 2])
    error('AFDM: codingMode 必须为 1（无编码）或 2（有编码）。');
end

if Lcpp < 0 || Lcpp > N
    error('AFDM: CPP 长度 Lcpp 必须满足 0 <= Lcpp <= N。');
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
    error('AFDM: 输入比特长度应为 %d，但当前长度为 %d。', expectedLen, numel(txBits));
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
    error('AFDM: 调制比特长度必须等于 2N。当前长度 = %d, 2N = %d。', numel(modBits), 2*N);
end

% ----------------------------
% 2. QPSK 调制
% ----------------------------
x = qammod(modBits, 4, ...
    'InputType', 'bit', ...
    'UnitAveragePower', true);

% ----------------------------
% 3. 构造单位酉 DFT 矩阵
% ----------------------------
F = dftmtx(N) / sqrt(N);

% ----------------------------
% 4. AFDM 的 DAFT/IDAFT 变换矩阵
%    A = Lambda_c2 * F * Lambda_c1
% ----------------------------
n = (0:N-1).';
Lc1 = diag(exp(-1j * 2*pi * c1 * (n.^2)));
Lc2 = diag(exp(-1j * 2*pi * c2 * (n.^2)));
A = Lc2 * F * Lc1;

% ----------------------------
% 5. 时域信号：IDAFT
% ----------------------------
sTime = A' * x;

% ----------------------------
% 6. 严格构造 CPP 插入矩阵 Pcpp
%    这里修正了 MATLAB 1-based 索引：
%    tailIdx = N + nNeg + 1
% ----------------------------
Pcpp = zeros(N + Lcpp, N);

% 前缀部分：第 1 到 Lcpp 行
for m = 1:Lcpp
    % 负索引 n = -Lcpp, ..., -1
    nNeg = -Lcpp + (m - 1);

    % 对应尾部样本索引（1-based）
    % 0-based 理论里是 N + nNeg，对应到 MATLAB 需要 +1
    tailIdx = N + nNeg + 1;

    % 理论中的相位补偿项
    phase = exp(1j * 2*pi * c1 * (N^2 + 2*N*nNeg));

    % 插入矩阵
    Pcpp(m, tailIdx) = phase;
end

% 主体部分：后 N 行直接拷贝原时域信号
Pcpp(Lcpp+1:end, :) = eye(N);

% 发射信号
tx = Pcpp * sTime;

% ----------------------------
% 7. 双选择性信道
% ----------------------------
[rxNoiseless, G] = channel(tx, delays, dopplers, gains, N);

% ----------------------------
% 8. 加 AWGN
% ----------------------------
sigma2 = 10^(-snrDb/10);
noise = sqrt(sigma2/2) * (randn(size(rxNoiseless)) + 1j*randn(size(rxNoiseless)));
rx = rxNoiseless + noise;

% ----------------------------
% 9. 去 CPP
% ----------------------------
if Lcpp == 0
    yTime = rx;
    Rcpp = eye(N);
else
    Rcpp = [zeros(N, Lcpp), eye(N)];
    yTime = Rcpp * rx;
end

% ----------------------------
% 10. DAFT 变换
% ----------------------------
y = A * yTime;

% ----------------------------
% 11. 严格理论等效信道矩阵
% ----------------------------
if Lcpp == 0
    Heff = A * G * A';
else
    Heff = A * Rcpp * G * Pcpp * A';
end

% ----------------------------
% 12. LMMSE 均衡
% ----------------------------
xHat = (Heff' * Heff + sigma2 * eye(N)) \ (Heff' * y);

% ----------------------------
% 13. QPSK 解调
% ----------------------------
rxModBits = qamdemod(xHat, 4, ...
    'OutputType', 'bit', ...
    'UnitAveragePower', true);

% ----------------------------
% 14. 若有编码，则解交织 + Viterbi 译码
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

    % 终止卷积码：补 6 个尾比特
    terminatedBits = [infoBits; zeros(mem, 1)];

    % 卷积编码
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