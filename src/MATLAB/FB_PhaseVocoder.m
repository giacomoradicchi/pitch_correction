
%% Parameters

% p > q -> gets faster
% p < q -> gets slower
% p = q -> stays the same
% stretch factor = p/q

p = 1;                  % stretch factor's numerator        (integer) 
q = 2;                  % stretch factor's denominator      (integer)

%[x, fs] = audioread("speech_dft.wav");
fs = 48000;
L = 1 * fs;
t = (0 : L - 1)' / fs; 
f = 440;
x = cos(2 * pi * f * t);

B = fs/2;               % Signal band                           [Hz]
f1 = 100;               % Central freq of band-pass filter 1    [Hz]
N = ceil(B/f1) + 1;     % Number of band-pass filter

%% Upsample in order to reduce error given by non-linear function
U = 2;
x = resample(x, U, 1);
fs = fs * U;
L = length(x);          % number of samples
t = (0:L-1).' / fs;     % Time axes


%% Verifying frequency response

Nfft = fs;
f_shift = linspace(-fs/2, fs/2, Nfft);  % Frequency axes
H_sum = zeros(Nfft, 1);                 % sum of all filter's freq response 

% plotting of every filter's impulse response
figure(1);
for n = 0 : N-1
    gn = bpfilter(n, fs, f1);               % nth BP-Filter (centered in
                                            % f_n = n*f1 Hz)
    [Hn, ~] = freqz(gn, 1, Nfft, 'whole');  % gn frequency response
    Hn_centered = fftshift(Hn);             % fftshift to center Hn
    H_sum = H_sum + Hn_centered;            % update sum 
    plot(f_shift, abs(Hn_centered)); hold on;    % plot of nth frequency resp.
end
title("Filter's frequency response");
xlabel("Frequency [Hz]");
ylabel("Magnitude");

% check if sum's frequency response is constant
figure(2);
subplot(311);
plot(f_shift, abs(H_sum));
title("Magnitude of the Sum of the filter's frequency response");
xlabel("Frequency [Hz]");
ylabel("Magnitude");

subplot(312);
phase_unwrapped = unwrap(angle(H_sum));
plot(f_shift, phase_unwrapped);
title("Phase of the sum of the filter's frequency response (unwrapped)");
xlabel("Frequency [Hz]");
ylabel("Phase");

subplot(313);
grpdelay(H_sum);
%grp_delay = - 1/(2*pi) * diff(phase_unwrapped) / (1 / Nfft);
%grp_delay = [grp_delay; grp_delay(end)];
%plot(f_shift, grp_delay);





%% Verifying original signal reconstruction

x_reconstructed = zeros(L, 1);
figure(3);
subplot(211);

for n = 0 : N-1
    gn = bpfilter(n, fs, f1);               % nth BP-Filter (centered in
                                            % f_n = n*f1 Hz)
    xn = conv(x, gn, 'same');               % convolution with filter
    x_reconstructed = x_reconstructed + xn;
    Xn = freqz(xn, 1, Nfft, "whole");
    Xn_centered = fftshift(Xn);
    plot(f_shift, abs(Xn_centered)); hold on;
end

title("Magnitude of each convolution spectrum");
xlabel("Frequency [Hz]");
ylabel("Magnitude");


subplot(212);
X = freqz(x, 1, Nfft, "whole");
X_centered = fftshift(X);
plot(f_shift, abs(X_centered));
title("Magnitude of original spectrum");
xlabel("Frequency [Hz]");
ylabel("Magnitude");


figure(4);
plot(t, x);
hold on;
plot(t, x_reconstructed);
ylim([-1.2, 1.2]);
title("Original signal vs Signal reconstructed with BP Filters");
xlabel("Time [s]");
ylabel("Volume");
legend("Original signal", "Reconstructed signal");



%sound(x_reconstructed, sr);
disp("snr between original signal and reconstructed: " + SNR(x, x_reconstructed) + "dB");

%% Verifying original signal reconstruction with I/Q modulation

h0 = bpfilter(0, fs, f1); % centered in base band (area = 1)

x_rec_with_iq = zeros(L, 1);

for n = 0 : N-1
    fn = n * f1;
    [x_c, x_s] = iq_demodulation(x, h0, t, fn);
    x_n = iq_modulation(x_c, x_s, t, fn);
    x_rec_with_iq = x_rec_with_iq + x_n;
end

disp("snr between original signal and reconstructed with i/q modulation: " ...
    + SNR(x, x_rec_with_iq) + "dB");

figure(5);

plot(t, x);
hold on;
plot(t, x_rec_with_iq);
ylim([-1.2, 1.2]);
title("Original signal vs Signal reconstructed with i/q modulation");
xlabel("Time [s]");
ylabel("Volume");
legend("Original signal", "Reconstructed signal");





%% Verifying original signal reconstruction with oscillators

h = bpfilter(0, fs, f1); % centered in base band

x_synt = zeros(L, 1);
Ts = 1/fs;


for n = 0 : N-1

    % Analysis (amplitude, frequency and intial phase)
    fn = n * f1;
    [An, vn, p0n] = analisys_filter(x, h, fn, t, Ts);

    % Syntesis
    % With trapezoids 
    %vn_next = [vn(2:end); vn(end)];
    %vn_mean = (vn + vn_next) / 2;
    %x_synt_n_phase = p0n + cumsum(2*pi*vn_mean*Ts);     % reconstructing phase 
                                                            % with cumulative sum
                                            
    % with rectangles (Reimann)
    x_synt_n_phase = p0n + cumsum(2*pi*vn*Ts);

    xn_synt = An .* cos(x_synt_n_phase);
    x_synt = x_synt + xn_synt;
end

figure(6);
plot(t, x);
hold on;
plot(t, x_synt);
ylim([-1.2, 1.2]);
title("Original signal vs Signal reconstructed with oscillators");
xlabel("Time [s]");
ylabel("Volume");
legend("Original Signal", "Reconstructed signal");




%sound(x_synt, fs);

disp("snr between original signal and reconstructed with oscillators: " ...
    + SNR(x, x_synt) + "dB");

[C, l] = xcorr(x, x_synt);
figure(8);
plot(l, C);
title("Cross-correlation between original signal and reconstructed one");
xlabel("Lag");
ylabel("Cross-correlation");

%% Time stretch

alpha = p/q;                    % stretch factor   
h = bpfilter(0, fs, f1);        % centered in base band      
new_L = round(L * alpha);
new_t = (0 : new_L - 1) / fs;
y = zeros(new_L, 1);
Ts = 1/fs;

for n = 0 : N-1

    % Analysis (amplitude, frequency and initial phase)
    fn = n * f1;
    [An, vn, p0n] = analisys_filter(x, h, fn, t, Ts);

    % Syntesis
    An = resample(An, p, q); %An = resample(An, new_L, L);
    vn = resample(vn, p, q); %vn = resample(vn, new_L, L);

    yn_phase = p0n + cumsum(2*pi*vn*Ts);    % reconstructing phase with 
                                            % cumulative sum
    yn = An .* cos(yn_phase);
    y = y + yn;
end


figure(9);

plot(new_t, y);
ylim([-1.2, 1.2]);
title("Stretched signal (alpha = " + alpha + ")");
xlabel("Time [s]");
ylabel("Volume");

sound(y, fs);



%% Pitch shift
x_pitched = resample(y, q, p);

figure(10);
subplot(211);
spectrogram(x, 1024, 512, 2048, 'yaxis');
title('Spectrogram of original signal');
subplot(212);
spectrogram(x, 1024, 512, 2048, 'yaxis');
title('Spectrogram of pitched signal');

%% Functions

function g_n = bpfilter(n, fs, f1) 
    % raised cosine filter:
    beta = 0.5;             % Roll-off 
    span = 20;              % Filter length in symbols
    sps = floor(fs / f1);          % samples per symbols (-> length T = span * sps)
    h = rcosdesign(beta, span, sps, 'normal'); % 'normal' or 'sqrt'

    h = h / sum(h);         % Normalize so area will be 1

    % case n < 0 -> error
    if n < 0 
        error("invalid n = %d. Value has to be positive.", n);
    end
    
    % case n = 0 -> area has to be 1 (central filter)
    if n == 0 
        g_n = h;
        return;
    end

    % case n > 0 -> area has to be 2 to compensate cosine 
    M = length(h);
    mid = (M-1)/2;
    t_filter = ((0:M-1) - mid) / fs; % time axes of h 
    g_n = 2 * h.* cos(2 * pi * n*f1 * t_filter);
end

function [x_c, x_s] = iq_demodulation(signal, lpFilter, t, f) 
    % assuming lpFilter has an area of 1
    
    lpFilter = lpFilter(:);
    x = signal(:);
    t = t(:);

    if f == 0 
        x_c = conv(+x, lpFilter, "same");
        x_s = zeros(size(signal));
        return;
    end

    

    x_c = conv(+x.*cos(2*pi*f*t) * 2, lpFilter, "same"); % in phase signal
    x_s = conv(-x.*sin(2*pi*f*t) * 2, lpFilter, "same"); % in quadrature signal

end


function x = iq_modulation(x_c, x_s, t, f) 
    x = x_c.*cos(2*pi*f*t) - x_s.*sin(2*pi*f*t);
end

function [Amplitude, instantaneous_frequency, initial_phase] = ...
    analisys_filter(signal, lpFilter, fn, t, Ts) 
    
    signal = [0; signal(1:end-1)];


    % I/Q Demodulation
    [x_c, x_s] = iq_demodulation(signal, lpFilter, t, fn);

    Amplitude = sqrt(x_c.^2 + x_s.^2);
    phase = atan2(x_s, x_c);
    initial_phase = phase(1);
    phase_unwrapped = unwrap(phase);
    
    phase_diff = diff(phase_unwrapped);
    forward_euler = [phase_diff; 0] / Ts;     % y_i+1 - y_i
    backward_euler = [0; phase_diff] / Ts;      % y_i - y_i-1
  
    % mean of both derivatives (forward and backward euler)
    centered_euler = (forward_euler + backward_euler) / 2;

    instantaneous_frequency = centered_euler / (2*pi) + fn; 

end

function snr = SNR(signal, modified_signal)
    [S, X] = alignsignals(signal(:), modified_signal(:));
    
    L = min(length(S), length(X));
    S = S(1:L);
    X = X(1:L);

    % Removing mean
    S_zero = S - mean(S);
    X_zero = X - mean(X);

    % Getting noise
    noise = X_zero - S_zero;
    
    % Getting average power
    P_s = var(S_zero);
    P_n = var(noise);
    
    % Calculating SNR
    snr = 10 * log10(P_s / P_n);
end