function value = delay_samples(cfg)
%DELAY_SAMPLES RMS-задержка в отсчётах. tauRms сохранено для старых вызовов.
if isfield(cfg,'tauRmsSec')
    validateattributes(cfg.sampleRateHz,{'numeric'},{'scalar','real','finite','positive'});
    value = cfg.tauRmsSec * cfg.sampleRateHz;
elseif isfield(cfg,'tauRms')
    value = cfg.tauRms;
elseif isfield(cfg,'tauRmsSamples')
    value = cfg.tauRmsSamples;
else
    value = 1;
end
validateattributes(value,{'numeric'},{'scalar','real','finite','nonnegative'});
end
