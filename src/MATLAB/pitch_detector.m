function F0 = pitch_detector(x, fs, fmin, fmax) 
    % ==================
    % === Parameters ===
    % ==================
    
    % Designed for M = 1024 samples at 44.1 kHz or 48 kHz sampling rates.
    % (M >= taumax)

    x = x(:);                   % ensure x is a column vector
    taumin = floor(fs / fmax);  % tau bounds (min)
    taumax = ceil(fs / fmin);   % tau bounds (max)
    M = length(x);              % length of original x
    N = 2^nextpow2(2*M - 1);    % length of x padded (make it a 
                                % pow2 so the FFT will be more efficient)
    
    % ======================
    % === Wiener-Khinchin ===
    % ======================
    x = [x; zeros(N - M, 1)];   % apply zero padding
    X = fft(x);                 % compute FFT
    S = X.*conj(X);             % Energy Spectral Density
    R = ifft(S);                % Autocorrelation (Wiener-Khinchin Theorem)
    R = real(R);                % ensure R is real (avoid round errors)

    % =======================
    % === Pitch detection ===
    % =======================

    R = R(taumin + 1: taumax + 1); 
    [~, tau] = max(R);
    tau = tau + taumin - 1;     

    F0 = fs / tau;

end
