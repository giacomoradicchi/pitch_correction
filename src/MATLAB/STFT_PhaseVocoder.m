%% Parameters
[x, fs] = audioread("speech_dft.wav");
L = length(x);
windowLength = 128;
hannWindow = hann(windowLength, 'periodic');
analysisWindow = sqrt(hannWindow);
synthesisWindow = sqrt(hannWindow);
hopLength = windowLength/4;
t = (0:L-1)/fs;
alpha = 2^(1/12); % stretch factor (<1 compresses, >1 stretches)
  
%% Verify window properties

figure(1);
plot(hannWindow);
title("Hann Window in time");

figure(2);
freqz(hannWindow);
title("Hann Window frequency response");

% compute the sum of window h[nR] (R = hopLength)
colaSum = 0;
for ii = 0:hopLength:windowLength-1
    colaSum = colaSum + hannWindow(ii+1);
end

disp("Sum of h[nR]: " + colaSum);
disp("Expected sum of h[nR] based on math: " + windowLength/(2*hopLength));


%% Reconstruct signal with OLA:
pad_length = windowLength;
x_padded = [zeros(pad_length, 1); x; zeros(pad_length, 1)];
y = zeros(size(x_padded));
L_padded = length(x_padded);

for ii = 0 : hopLength : L_padded
    indx1 = max(1, ii + 1);
    indx2 = min(L_padded, ii + windowLength);

    y(indx1:indx2) = y(indx1:indx2) + x_padded(indx1:indx2).*hannWindow(1: indx2-indx1+1);
end

% trim y to remove padding
y = y(pad_length + 1: pad_length + L);

% normalize 
y = y / colaSum;

figure(3);
plot(t, x);
hold on;
plot(t, y);
title("Original signal vs Reconstructed with OLA");
legend("Original signal", "Reconstructed signal");
xlabel("Time [s]");
ylabel("Volume");


disp("snr between x and y: " + snr(x, y-x) + "dB");


%% Reconstruct signal with STFT

% 0. Padding
pad_length = windowLength;
x_padded = [zeros(pad_length, 1); x; zeros(pad_length, 1)];
L_padded = length(x_padded);

% 1. Analisys
% compute numFrames based on windowLength and hopLength
numFrames = floor((L_padded - windowLength) / hopLength) + 1;

% init STFT matrix (rows = frame, cols = frequency bin)
X_stft = zeros(numFrames, windowLength);

for u = 1:numFrames
    startIdx = (u - 1) * hopLength + 1;
    endIdx = startIdx + windowLength - 1;
    
    % frame extraction
    frame = x_padded(startIdx:endIdx).* analysisWindow;
    
    % compute frame FFT and save it in STFT matrix
    X_stft(u, :) = fft(frame);
end

% Syntesis (I-STFT)
y_stft = zeros(L_padded, 1);

for u = 1:numFrames
    startIdx = (u - 1) * hopLength + 1;
    endIdx = startIdx + windowLength - 1;
    
    % Compute i-fft of n-th frame
    frame_recon = real(ifft(X_stft(u, :)))';

    % applying OLA with syntesis window
    y_stft(startIdx:endIdx) = y_stft(startIdx:endIdx) + (frame_recon .* synthesisWindow);
end

% trim to remove pad
y_stft = y_stft(pad_length + 1: pad_length + L);

% normalize to avoid gain given by h[nR]
y_stft = y_stft / colaSum;

figure(4);
plot(t, x);
hold on;
plot(t, y_stft);
title("Original signal vs Reconstructed with STFT");
legend("Original signal", "STFT Reconstructed signal");
xlabel("Time [s]");
ylabel("Amplitude");

disp("SNR between x and y_stft (STFT reconstruction): " + snr(x, x - y_stft) + " dB");

%% Time-Stretch with STFT (Phase Vocoder)

hopAnalysis = hopLength; 
hopSynthesis = round(alpha * hopAnalysis); % Rs = alpha * Ra 

% --- Padding ---
pad_length = windowLength;
x_padded = [zeros(pad_length, 1); x; zeros(pad_length, 1)];
L_padded = length(x_padded);

% --- Analysis ---
numFrames = floor((L_padded - windowLength) / hopAnalysis) + 1;
X_stft = zeros(numFrames, windowLength);

for u = 1:numFrames
    startIdx = (u - 1) * hopAnalysis + 1;
    endIdx = startIdx + windowLength - 1;

    % frame extraction
    frame = x_padded(startIdx:endIdx) .* analysisWindow;
    
    % compute frame FFT and save it in STFT matrix
    X_stft(u, :) = fft(frame);
end

% --- Synthesis with Phase Coherence ---
% Calculate exact maximum length for the stretched signal
L_stretch = (numFrames - 1) * hopSynthesis + windowLength; 
y_stretch = zeros(L_stretch, 1);

% Initialize phase accumulator with the phase of the first frame
phi_accum = angle(X_stft(1, :))'; 

% Central bin frequency (column vector for matrix compatibility)
bin_freqs = 2 * pi * (0:windowLength-1)' / windowLength;

% Process first frame ( u = 1 ) directly to initialize OLA
frame_recon = real(ifft(X_stft(1, :)))' .* synthesisWindow;
y_stretch(1:windowLength) = y_stretch(1:windowLength) + frame_recon;

for u = 2:numFrames
    % 1. Extract magnitude and phase (transposed to column vectors)
    mag = abs(X_stft(u, :))';
    phase_curr = angle(X_stft(u, :))';
    phase_prev = angle(X_stft(u-1, :))';
    
    % 2. Compute the heterodyne phase increment
    delta_phi = (phase_curr - phase_prev) - (hopAnalysis * bin_freqs);
    
    % 3. Phase wrapping between [-pi, pi]
    delta_phi_wrapped = mod(delta_phi + pi, 2*pi) - pi;
    
    % 4. Compute angular instantaneous frequency
    omega_inst = bin_freqs + (delta_phi_wrapped / hopAnalysis);
    
    % 5. Phase propagation formula (synthesis hop)
    phi_accum = phi_accum + (hopSynthesis * omega_inst);
    
    % 6. Reconstruct spectrum with phase coherence
    X_reconstructed = mag .* exp(1i * phi_accum);
    
    % 7. Synthesis Overlap-Add (OLA)
    s_startIdx = (u - 1) * hopSynthesis + 1;
    s_endIdx = s_startIdx + windowLength - 1;
    
    % Compute IFFT of the reconstructed frame
    frame_recon = real(ifft(X_reconstructed)) .* synthesisWindow;
    
    % Overlap-Add into the stretched output vector
    y_stretch(s_startIdx:s_endIdx) = y_stretch(s_startIdx:s_endIdx) + frame_recon;
end

% trim to remove pad
pad_synth_start = round(pad_length * (hopSynthesis / hopAnalysis));
L_stretch_target = floor(L * alpha); % expected length
y_stretch = y_stretch(pad_synth_start + 1 : pad_synth_start + L_stretch_target);

% Final normalization to avoid clipping
y_stretch = y_stretch / max(abs(y_stretch));

% Restore original volume
y_stretch = y_stretch * max(abs(x));

t_stretch = (0:length(y_stretch)-1)/fs;
figure(5);
subplot(2,1,1); plot(t, x); 
title("Original");
subplot(2,1,2); plot(t_stretch, y_stretch); 
title("Time-Stretched (\alpha = " + alpha + ")");
xlabel("Time [s]");

%sound(y_stretch, fs);

%% Time-Stretch with STFT Resampled (Spectral Interpolation)
R = hopLength; % Constant hop length (Rs = Ra = R)

% --- Padding ---
pad_length = windowLength;
x_padded = [zeros(pad_length, 1); x; zeros(pad_length, 1)];
L_padded = length(x_padded);

% --- 1. Analysis ---
numFramesAnalysis = floor((L_padded - windowLength) / R) + 1;
X_stft = zeros(numFramesAnalysis, windowLength);

for u_idx = 1:numFramesAnalysis
    startIdx = (u_idx - 1) * R + 1;
    endIdx = startIdx + windowLength - 1;
    
    % Frame extraction with analysis window and FFT
    frame = x_padded(startIdx:endIdx) .* analysisWindow;
    X_stft(u_idx, :) = fft(frame);
end

% Compute bin frequencies
bin_freqs = 2 * pi * (0:windowLength-1)' / windowLength;

% --- 2. Synthesis ---
% Calculate the number of synthesis frames
L_stretch = round(L * alpha);
numFramesSynthesis = floor((L_stretch - windowLength) / R) + 1;
y_stretch_interp = zeros(L_stretch, 1);

% Initialization of the first synthesis frame (i = 1 maps to u = 1)
phi_accum = angle(X_stft(1, :))';
mag_first = abs(X_stft(1, :))';
X_recon = mag_first .* exp(1i * phi_accum);
frame_recon = real(ifft(X_recon)) .* synthesisWindow;
y_stretch_interp(1:windowLength) = frame_recon;

% Loop over synthesis frames
for i = 2:numFramesSynthesis
    
    % Fractional mapping on the analysis frame axis
    u_frac = (i - 1) / alpha + 1; 
    
    % Adjacent analysis frame indices
    u_floor = floor(u_frac);
    u_ceil = ceil(u_frac);
    
    % Constraint to avoid exceeding the STFT analysis length
    if u_ceil > numFramesAnalysis
        u_ceil = numFramesAnalysis;
        u_floor = numFramesAnalysis;
    end
    
    % Fractional part for linear interpolation
    mu = u_frac - u_floor;
    
    % --- A. Magnitude Interpolation ---
    mag_floor = abs(X_stft(u_floor, :))';
    mag_ceil  = abs(X_stft(u_ceil, :))';
    mag_interp = (1 - mu) * mag_floor + mu * mag_ceil;
    
    % --- B. Phase Propagation ---
    % Calculate instantaneous frequency
    if u_floor > 1
        phase_curr = angle(X_stft(u_floor, :))';
        phase_prev = angle(X_stft(u_floor - 1, :))';
        
        % Compute the heterodyne phase increment
        delta_phi = (phase_curr - phase_prev) - (R * bin_freqs);
        
        % Phase wrapping between [-pi, pi]
        delta_phi_wrapped = mod(delta_phi + pi, 2*pi) - pi;
        
        % Compute angular instantaneous frequency
        omega_inst = bin_freqs + (delta_phi_wrapped / R);
    else
        % Fallback for the very first frame boundary
        omega_inst = bin_freqs;
    end
    
    % Phase accumulation (synthesis phase update)
    phi_accum = phi_accum + (R * omega_inst);
    
    % --- C. Reconstruction and Overlap-Add ---
    X_reconstructed = mag_interp .* exp(1i * phi_accum);
    
    s_startIdx = (i - 1) * R + 1;
    s_endIdx = s_startIdx + windowLength - 1;
    
    frame_recon = real(ifft(X_reconstructed)) .* synthesisWindow;
    
    % Overlap-Add onto the output signal
    y_stretch_interp(s_startIdx:s_endIdx) = y_stretch_interp(s_startIdx:s_endIdx) + frame_recon;
end

% --- 3. Padding Removal ---
pad_synth_samples = pad_length; 
L_stretch_target = floor(L * alpha); % Expected final actual length
y_stretch_interp = y_stretch_interp(pad_synth_samples + 1 : min(L_stretch_target, pad_synth_samples + L_stretch_target));

% Final normalization to avoid clipping
y_stretch_interp = y_stretch_interp / max(abs(y_stretch_interp));

% Restore original volume
y_stretch_interp = y_stretch_interp * max(abs(x));

t_stretch_interp = (0:length(y_stretch_interp)-1) / fs;

figure(6);
subplot(2,1,1); plot(t, x); 
title("Original");
subplot(2,1,2); plot(t_stretch_interp, y_stretch_interp); 
title("Time-Stretched with interpolation (\alpha = " + alpha + ")");
xlabel("Time [s]");