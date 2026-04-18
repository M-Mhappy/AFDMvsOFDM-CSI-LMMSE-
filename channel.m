function [rx, G] = channel(tx, delays, dopplers, gains, Nfft)
% channel.m
% =========================================================================
% 功能：
%   构造并应用双选择性信道（时延 + 多普勒），返回无噪声接收信号
%   和时域信道矩阵 G。
%
% 输入：
%   tx       : 发射信号
%   delays   : 各径整数时延（采样点）
%   dopplers : 各径归一化多普勒
%   gains    : 各径复增益
%   Nfft     : 归一化多普勒所使用的 FFT 长度
%
% 输出：
%   rx : 无噪声接收信号
%   G  : 时域信道矩阵
% =========================================================================

tx = tx(:);
Nt = length(tx);

delays = delays(:);
dopplers = dopplers(:);
gains = gains(:);

P = length(gains);

if length(delays) ~= P || length(dopplers) ~= P
    error('channel.m: delays / dopplers / gains 的长度必须一致。');
end

G = zeros(Nt, Nt);

for p = 1:P
    lp = round(delays(p));
    nu = dopplers(p);
    hp = gains(p);

    for n = 0:Nt-1
        m = n - lp;
        if m >= 0 && m < Nt
            G(n+1, m+1) = G(n+1, m+1) + hp * exp(-1j * 2*pi * nu * n / Nfft);
        end
    end
end

rx = G * tx;
end