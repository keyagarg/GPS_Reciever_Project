% Test script: replicates the tutorial's correlation example with generated codes
clear; close all;

%% 1) Basic sanity checks
c1 = ca_code(1);
assert(numel(c1) == 1023);
assert(isequal(c1(1:10), [1 1 -1 -1 1 -1 -1 -1 -1 -1]));  % PRN1 starts 1100100000
assert(sum(c1) == 1);                                       % 512 ones, 511 zeros -> chips sum to +1

% Gold-code correlation values (circular) should be only {-65, -1, 63}
for prn = 1:32
    c = ca_code(prn);
    ac = real(ifft(fft(c) .* conj(fft(c))));
    assert(round(ac(1)) == 1023);
    assert(all(ismember(round(ac(2:end)), [-65 -1 63])));
end
disp('Code generator checks passed.');

%% 2) Sample at 4.092 MHz (4 samples/chip), 1 ms = 4092 samples
fs = 4.092e6;
x1 = ca_sample(1, fs, 4092);
x2 = ca_sample(4, fs, 4092);

corr_circ = @(a, b) real(ifft(fft(a) .* conj(fft(b))));  % circular correlation
lags = 0:4091;

figure;
subplot(2,1,1);
plot(lags/4, corr_circ(x1, x1), '-');
xlabel('Delay \tau (chips)'); ylabel('Correlation'); title('PRN 1 autocorrelation');
subplot(2,1,2);
plot(lags/4, corr_circ(x1, x2), '-');
xlabel('Delay \tau (chips)'); ylabel('Correlation'); title('PRN 1 vs PRN 2 cross-correlation');

%% 3) Non-integer sample rate and code-phase offset
y = ca_sample(7, 2.5e6, 2500, 100.5);   % 1 ms at 2.5 MHz, starting 100.5 chips in
fprintf('Sampled %d points at 2.5 MHz, first values: %s\n', numel(y), mat2str(y(1:8)));
