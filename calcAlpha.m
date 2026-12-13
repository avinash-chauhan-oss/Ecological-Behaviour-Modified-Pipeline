function alpha = calcAlpha(gc, gm)
    S = pipelineSettings();
    viab = S.viabilityTol;   % viability threshold
    if isnan(gm) || gm < viab
        if isnan(gc) || gc < viab
            alpha = 0.0;
        else
            alpha = 1.0;
        end
    else
        alpha = (gc - gm) / gm;
    end
end
