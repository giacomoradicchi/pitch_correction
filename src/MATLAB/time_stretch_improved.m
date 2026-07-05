function y = time_stretch_improved(x, p, q)
    % stretches a function by a factor of p/q (p and q both integers)

    % IMPROVED VERSION: computationally worse, but sounds better 
    % (maximise number of windows)

    p = round(p);
    q = round(q);

    if (p < 0 || q < 0)
        error("p and q must be positive integers");
    end

    alpha = p/q;

    if (p == q)                         % alpha = 1 (no stretch)
        y = x;
    elseif (p < q)                      % alpha < 1 (shorter audio)
        y = time_stretch_STFT(x, alpha);
    else                                % alpha > 1 (longer audio)
        y = time_stretch_STFT_interp(x, alpha);
    end
end