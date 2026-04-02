function [oriented_signal, is_flipped] = correct_polarity(signal, rough_QRS, fs)
    
    win_samples = round(0.05 * fs);
    pos_sum = 0;
    neg_sum = 0;
    valid_beats = 0;

    for k = 1:length(rough_QRS)
        idx = rough_QRS(k);

        start_idx = max(1, idx - win_samples);
        end_idx = min(length(signal), idx + win_samples);
        
        window_sig = signal(start_idx:end_idx);
        
       
        pos_sum = pos_sum + max(window_sig);
        neg_sum = neg_sum + abs(min(window_sig));
        valid_beats = valid_beats + 1;
    end

  
    if (neg_sum / valid_beats) > (pos_sum / valid_beats)
        oriented_signal = -signal; 
        is_flipped = true;
    else
        oriented_signal = signal; 
        is_flipped = false;
    end
end