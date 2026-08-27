%% LoRa BER Simulation with Reed-Solomon Coding
% This script evaluates the bit error rate (BER) of a LoRa link with and
% without Reed-Solomon (RS) decoding over an additive white Gaussian noise
% (AWGN) channel.
%
% Requirements:
%   - Communications Toolbox
%   - The custom genChirp.m function must be available on the MATLAB path

clear;
clc;
close all;

%% LoRa signal parameters
spreadingFactor  = 8;
symbolLength     = 2^spreadingFactor;
bandwidth        = 125e3;   % Reserved for time/frequency analysis
oversamplingRate = 1;

%% Reed-Solomon code parameters
numInformationBits  = 1056;
fieldDegree         = spreadingFactor;  % RS symbols belong to GF(2^m)
messageLength       = numInformationBits / fieldDegree;
codewordLength      = 162;
codeRate            = messageLength / codewordLength;

% Primitive polynomial for GF(2^12): x^12 + x^6 + x^4 + x^1 + 1
% Primitive polynomial for GF(2^10): x^10 + x^3 + 1.
% Primitive polynomial for GF(2^8): x^8 + x^4 + x^3 + x^2 + 1
% Coefficients are listed in descending order of powers.
primitivePolynomial = [1 0 0 0 1 1 1 0 1];

% Check parameter consistency before creating the RS System objects.
assert(mod(numInformationBits, fieldDegree) == 0, ...
    'numInformationBits must be divisible by fieldDegree.');
assert(fieldDegree == spreadingFactor, ...
    ['This implementation maps one GF(2^m) symbol to one LoRa symbol, ' ...
     'so fieldDegree must equal spreadingFactor.']);
assert(messageLength < codewordLength, ...
    'messageLength must be smaller than codewordLength.');
assert(codewordLength <= 2^fieldDegree - 1, ...
    'codewordLength exceeds the maximum length supported by GF(2^m).');
assert(mod(codewordLength - messageLength, 2) == 0, ...
    'codewordLength - messageLength must be even for an RS code.');

rsEncoder = comm.RSEncoder( ...
    'CodewordLength', codewordLength, ...
    'MessageLength', messageLength, ...
    'BitInput', false, ...
    'PrimitivePolynomialSource', 'Property', ...
    'PrimitivePolynomial', primitivePolynomial, ...
    'GeneratorPolynomialSource', 'Auto');

rsDecoder = comm.RSDecoder( ...
    'CodewordLength', codewordLength, ...
    'MessageLength', messageLength, ...
    'BitInput', false, ...
    'PrimitivePolynomialSource', 'Property', ...
    'PrimitivePolynomial', primitivePolynomial, ...
    'GeneratorPolynomialSource', 'Auto');

% Each GF(2^m) symbol is mapped directly to one LoRa symbol because m = SF.
numTransmitSymbols = codewordLength;

%% Simulation parameters
ebNoDb                 = 2:0.5:2;  % Example: use 0:0.5:10 for a BER curve
numMonteCarloRuns      = 100;
fractionalTimingOffset = 0;

% Convert Eb/N0 to the sample-level SNR used by the waveform simulation.
% The conversion accounts for spreading gain and the RS code rate.
snrDb = ebNoDb ...
    - 10*log10(symbolLength / (spreadingFactor * codeRate));

timingOffsetSamples = fractionalTimingOffset * oversamplingRate;
assert(abs(timingOffsetSamples - round(timingOffsetSamples)) < 1e-12, ...
    ['fractionalTimingOffset * oversamplingRate must be an integer so ' ...
     'that the timing offset lies on the oversampled grid.']);
timingOffsetSamples = round(timingOffsetSamples);

%% Receiver initialization
% Generate the local downchirp used for dechirping the received upchirp.
[localDownchirp, ~] = genChirp(symbolLength, 1, symbolLength, ...
    0, 1, 1, 0);

% Precompute the bit labels of all FFT bins. This avoids repeatedly calling
% de2bi inside the Monte Carlo loop.
fftBinBitLabels = de2bi((0:symbolLength-1).', ...
    spreadingFactor, 'left-msb');

numSnrPoints = numel(snrDb);
preDecoderBitErrors  = zeros(numSnrPoints, numMonteCarloRuns);
postDecoderBitErrors = zeros(numSnrPoints, numMonteCarloRuns);

%% Monte Carlo simulation
for snrIndex = 1:numSnrPoints
    parfor runIndex = 1:numMonteCarloRuns
        %% Transmitter: source generation and RS encoding
        informationBits = randi([0 1], 1, numInformationBits);

        informationBitMatrix = reshape( ...
            informationBits, fieldDegree, messageLength).';
        messageSymbols = bi2de(informationBitMatrix, 'left-msb');
        encodedSymbols = step(rsEncoder, messageSymbols);

        encodedBitMatrix = de2bi( ...
            encodedSymbols, spreadingFactor, 'left-msb');
        encodedBits = reshape(encodedBitMatrix.', 1, []);

        %% Transmitter: LoRa chirp modulation
        numWaveformSamples = ...
            numTransmitSymbols * symbolLength * oversamplingRate;

        % One additional oversampling interval is retained as a guard region
        % for the timing-offset operation at the receiver.
        transmitSignal = zeros( ...
            1, numWaveformSamples + oversamplingRate);
        phase = 0;

        for symbolIndex = 1:numTransmitSymbols
            symbolValue = encodedSymbols(symbolIndex);
            [chirp, phase] = genChirp( ...
                symbolLength, oversamplingRate, ...
                oversamplingRate * symbolLength, ...
                symbolValue, 0, 1, phase);

            firstIndex = 1 + oversamplingRate * symbolLength ...
                * (symbolIndex - 1);
            lastIndex = oversamplingRate * symbolLength * symbolIndex;
            transmitSignal(firstIndex:lastIndex) = chirp;
        end

        %% AWGN channel
        signalAmplitude = 10^(snrDb(snrIndex) / 20);
        noise = sqrt(1/2) * ( ...
            randn(1, numel(transmitSignal)) ...
            + 1j*randn(1, numel(transmitSignal)));
        receiveSignal = signalAmplitude * transmitSignal + noise;

        % Select one sample per chip after applying the timing offset.
        numBasebandSamples = numTransmitSymbols * symbolLength;
        firstSample = timingOffsetSamples + oversamplingRate;
        sampleIndices = firstSample:oversamplingRate: ...
            firstSample + (numBasebandSamples - 1) * oversamplingRate;
        receiveSignalDownsampled = receiveSignal(sampleIndices);

        %% Receiver: dechirping, FFT demodulation, and hard decisions
        bitDecisionMetrics = zeros( ...
            1, numTransmitSymbols * spreadingFactor);

        for symbolIndex = 1:numTransmitSymbols
            firstIndex = 1 + symbolLength * (symbolIndex - 1);
            lastIndex = symbolLength * symbolIndex;
            receiveSamples = receiveSignalDownsampled(firstIndex:lastIndex);

            fftMagnitude = abs(fft(receiveSamples .* localDownchirp)).';
            symbolMetrics = zeros(1, spreadingFactor);

            % Max-log bit metric: compare the largest FFT magnitude among
            % bins labelled with bit 0 against that among bins with bit 1.
            for bitIndex = 1:spreadingFactor
                maxMetricForZero = max( ...
                    fftMagnitude(fftBinBitLabels(:, bitIndex) == 0));
                maxMetricForOne = max( ...
                    fftMagnitude(fftBinBitLabels(:, bitIndex) == 1));
                symbolMetrics(bitIndex) = ...
                    maxMetricForZero - maxMetricForOne;
            end

            firstBit = 1 + spreadingFactor * (symbolIndex - 1);
            lastBit = spreadingFactor * symbolIndex;
            bitRange = firstBit:lastBit;
            bitDecisionMetrics(bitRange) = symbolMetrics;
        end

        detectedEncodedBits = double(bitDecisionMetrics < 0);
        detectedBitMatrix = reshape( ...
            detectedEncodedBits, spreadingFactor, numTransmitSymbols).';
        detectedSymbols = bi2de(detectedBitMatrix, 'left-msb');

        %% RS decoding
        decodedSymbols = step(rsDecoder, detectedSymbols);
        decodedBitMatrix = de2bi( ...
            decodedSymbols, fieldDegree, 'left-msb');
        decodedInformationBits = reshape(decodedBitMatrix.', 1, []);

        %% Error counting
        % Pre-decoder BER compares all transmitted and detected coded bits.
        preDecoderBitErrors(snrIndex, runIndex) = nnz( ...
            detectedEncodedBits ~= encodedBits);

        % Post-decoder BER compares the decoded information bits with the
        % original information bits.
        postDecoderBitErrors(snrIndex, runIndex) = nnz( ...
            decodedInformationBits ~= informationBits);
    end
end

%% BER calculation and result display
berBeforeRsDecoding = sum(preDecoderBitErrors, 2) ...
    / (numTransmitSymbols * spreadingFactor * numMonteCarloRuns);
berAfterRsDecoding = sum(postDecoderBitErrors, 2) ...
    / (numInformationBits * numMonteCarloRuns);

results = table(ebNoDb(:), snrDb(:), ...
    berBeforeRsDecoding, berAfterRsDecoding, ...
    'VariableNames', {'EbNo_dB', 'SNR_dB', ...
    'BER_Before_RS_Decoding', 'BER_After_RS_Decoding'});

disp(results);