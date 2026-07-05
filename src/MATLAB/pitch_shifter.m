function y_pitched = pitch_shifter(x, alpha) 
    % alpha > 1: pitch shift up
    % alpha < 1: pitch shift down
    
    tolerance = 0.001;
    [p, q] = rat(alpha, tolerance);

    % ====================
    % === Time Stretch === <- same instant frequencies, different length 
    % ====================
    y_stretched = time_stretch_optimized(x, p/q);       % <- OPTIMIZED
    %y_stretched = time_stretch_improved(x, p, q);       % <- IMPROVED
    %y_stretched = time_stretch_matlab(x, p/q);


    % ================
    % === Resample === <- different frequency, same length as original signal
    % ================
    y_pitched = resample(y_stretched, q, p);
    Lx = length(x);
    Ly = length(y_pitched);
    y_pitched = [y_pitched(1:min(Lx, Ly)); zeros(max(0, Lx - Ly), 1)]; % ensure y_pitched has the same length of x
end