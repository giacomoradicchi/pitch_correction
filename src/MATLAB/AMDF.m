function amdf_val = AMDF(x, y, tau)
    % ==================
    % === Parameters ===
    % ==================
    Lx = length(x);                     % length of first signal
    Ly = length(y);                     % length of second signal
    
    % identify shorter and longer signal
    if Lx <= Ly
        short_sig = x(:);               % force column vector
        long_sig = y(:);                
        L_short = Lx;
        L_long = Ly;
    else
        short_sig = y(:);
        long_sig = x(:);
        L_short = Ly;
        L_long = Lx;
    end
    
    % =================
    % === Alignment ===
    % =================
    % long signal starts from the end - length of short signal + tau
    % (+1 is added for MATLAB 1-based indexing)
    startIdx = L_long - L_short + 1 + tau;
    endIdx = startIdx + L_short - 1;
    
    % ==================
    % ==== Compute =====
    % ==================
    % extract the frame from the longer signal
    long_frame = long_sig(startIdx:endIdx);
    
    % calculate the average mean difference function
    amdf_val = sum(abs(short_sig - long_frame)) / L_short;
end