function y_stretch = time_stretch_STFT(x, alpha)
    % ==================
    % === Parameters ===
    % ==================
    x = x(:);
    L = length(x);                      % signal length
    window = getHannWindowFunction();   % hann window
    N = length(window);                 % window length
    Ra = getHopLength();                % analysis hop length
    Rs = round(alpha * Ra);             % synthesis hop length
    analysisWindow = sqrt(window);      % analysis window
    synthesisWindow = sqrt(window);     % synthesis window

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

    K = floor((L_padded - N) / Ra) + 1; % num frames
    X = zeros(K, N);                    % STFT matrix 

    % populating STFT
    for u = 1 : K
        startIdx = (u - 1) * Ra + 1;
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
    L_stretch = N + (K - 1) * Rs;
    y_stretch = zeros(L_stretch, 1);

    % normalization vector (running sum of window at the synthesis hop)
    C = zeros(L_stretch, 1);

    % initialize phase accumulator with the phase of the first frame
    phi_accum = angle(X(1, :))';

    % central bin frequency
    W_n = 2 * pi * (0 : N - 1)' / N;

    % process first frame (u = 1) directly to initialize OLA
    frame_recon = real(ifft(X(1, :)))' .* synthesisWindow;
    y_stretch(1 : N) = y_stretch(1 : N) + frame_recon;
    C(1 : N) = C(1 : N) + window;

    % reconstruct next frames (u > 1)
    for u = 2 : K
        % 1. extract magnitude and phase
        mag = abs(X(u, :))';
        phase_curr = angle(X(u, :))';
        phase_prev = angle(X(u - 1, :))';
        
        % 2. heterodyne phase increment
        delta_phi = (phase_curr - phase_prev) - (Ra * W_n);
        
        % 3. phase wrapping between [-pi, pi]
        delta_phi_wrapped = mod(delta_phi + pi, 2*pi) - pi;
        
        % 4. compute angular instantaneous frequency
        w_n = W_n + (delta_phi_wrapped / Ra);   
        
        % 5. phase propagation formula (synthesis hop)
        phi_accum = phi_accum + (Rs * w_n);
        
        % 6. reconstruct spectrum with phase coherence
        Y = mag .* exp(1i * phi_accum);
        
        % 7. Synthesis Overlap-Add (OLA)
        s_startIdx = (u - 1) * Rs + 1;
        s_endIdx = s_startIdx + N - 1;
        
        % Compute IFFT of the reconstructed frame
        frame_recon = real(ifft(Y)) .* synthesisWindow;
        
        % Overlap-Add into the stretched output vector
        y_stretch(s_startIdx:s_endIdx) = y_stretch(s_startIdx:s_endIdx) + frame_recon;
        C(s_startIdx:s_endIdx) = C(s_startIdx:s_endIdx) + window;
    end

    % ============================
    % ==== WOLA Normalization ====
    % ============================

    y_stretch = y_stretch ./ max(C, eps);

    % ========================
    % ==== Remove padding ==== <- in order to match correct length
    % ========================

    L_stretch_target = round(alpha * L);
    pad_synth_samples = floor((L_stretch - L_stretch_target)/2);
    y_stretch = y_stretch(pad_synth_samples + 1 : pad_synth_samples + L_stretch_target);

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