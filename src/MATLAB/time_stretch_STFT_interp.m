function y_stretch_interp = time_stretch_STFT_interp(x, alpha)
    % ==================
    % === Parameters ===
    % ==================
    x = x(:);
    L = length(x);                      % signal length
    window = getHannWindowFunction();   % hann window
    N = length(window);                 % window length
    R = getHopLength();                 % same analysis and synthesis hop length
    analysisWindow = sqrt(window);      % analysis window
    synthesisWindow = sqrt(window);     % synthesis window
    C = N / (2 * R);                    % WOLA normalization constant

    % =================
    % ==== Padding ====
    % =================
    
    % padding in order to remove fade-in and fade-out given by hann window
    pad_length = N/2;
    x_padded = [zeros(pad_length, 1); x; zeros(pad_length, 1)];
    L_padded = length(x_padded);

    % ==================
    % ==== Analysis ====
    % ==================

    Ka = floor((L_padded - N) / R) + 1;  % num frames
    X = zeros(Ka, N);                    % STFT matrix 

    % populating STFT
    for u = 1 : Ka
        startIdx = (u - 1) * R + 1;
        endIdx = startIdx + N - 1;
    
        % frame extraction
        frame = x_padded(startIdx:endIdx) .* analysisWindow;
        
        % compute frame FFT and save it in STFT matrix
        X(u, :) = fft(frame);
    end
    
    % ===================
    % ==== Synthesis ====
    % ===================

    % calculate exact maximum length for the stretched signal
    % using Ks = number of synthesis frames
    Ks = floor((L_padded * alpha - N) / R) + 1;    % num frames synthesis
    L_stretch = N + (Ks - 1) * R;
    y_stretch_interp = zeros(L_stretch, 1);

    % initialize phase accumulator with the phase of the first frame
    phi_accum = angle(X(1, :))';

    % central bin frequency
    W_n = 2 * pi * (0 : N - 1)' / N;

    % initialization of the first synthesis frame (i = 1 maps to u = 1)
    frame_recon = real(ifft(X(1, :)))' .* synthesisWindow;
    y_stretch_interp(1 : N) = frame_recon;

    % calculate next frames
    for i = 2 : Ks
        
        % fractional mapping on the analysis frame axis
        u_frac = (i - 1) / alpha + 1; 
        
        % adjacent analysis frame indices
        u_floor = floor(u_frac);
        u_ceil = ceil(u_frac);
        
        % constraint to avoid exceeding the STFT analysis length
        if u_ceil > Ka
            u_ceil = Ka;
            u_floor = Ka;
        end
        
        % fractional part for linear interpolation
        mu = u_frac - u_floor;
        
        % magnitude linear Interpolation
        mag_floor = abs(X(u_floor, :))';
        mag_ceil  = abs(X(u_ceil, :))';
        mag_interp = (1 - mu) * mag_floor + mu * mag_ceil;

        % phase propagation
        % 1. extract phase
        phase_curr = angle(X(u_floor, :))';
        phase_prev = angle(X(max(1, u_floor - 1), :))';

        % 2. heterodyne phase increment
        delta_phi = (phase_curr - phase_prev) - (R * W_n);

        % 3. phase wrapping between [-pi, pi]
        delta_phi_wrapped = mod(delta_phi + pi, 2*pi) - pi;

        % 4. phase propagation formula (Ra = Rs = R)
        phi_accum = phi_accum + (R * W_n) + delta_phi_wrapped;

        % 5. reconstruct spectrum with phase coherence
        Y = mag_interp .* exp(1i * phi_accum);
        
        % 6. synthesis Overlap-Add (OLA)
        s_startIdx = (i - 1) * R + 1;
        s_endIdx = s_startIdx + N - 1;
        
        % compute IFFT of the reconstructed frame
        frame_recon = real(ifft(Y)) .* synthesisWindow;
        
        % overlap-Add into the stretched output vector
        y_stretch_interp(s_startIdx:s_endIdx) = y_stretch_interp(s_startIdx:s_endIdx) + frame_recon;
    end

    % ============================
    % ==== WOLA Normalization ====
    % ============================

    y_stretch_interp = y_stretch_interp / C;

    % ========================
    % ==== Remove padding ==== <- in order to match correct length
    % ========================

    L_stretch_target = round(alpha * L);
    pad_synth_samples = floor((L_stretch - L_stretch_target)/2);
    y_stretch_interp = y_stretch_interp(pad_synth_samples + 1 : pad_synth_samples + L_stretch_target);
end

%% Utils functions

function window = getHannWindowFunction() 
    windowLength = 2048;
    window = hann(windowLength, 'periodic');
end

function hopLength = getHopLength() 
    N = length(getHannWindowFunction());
    p = 4;
    hopLength = N / p;
end