function [samples,phaseAccum]=genChirp (N, osr, NN, mod_ind, down,  ampl,  phaseAccum)
% generate chirp signal

f0 = (2*pi*mod_ind)/N/osr;
fMin = -pi / osr; 
fMax = pi / osr;
fStep = (2 * pi) / (N * osr * osr);
f = fMin + f0-0.5*fStep;    
samples=[];
if (down)
    for i=0:NN-1
        f =f+ fStep;
        if (f > fMax)
            f = f-(fMax - fMin);
        end
        phaseAccum =phaseAccum- f;
        samples(i+1)= exp(phaseAccum*1j)*ampl;
    end    
else
    for i=0:NN-1
        f = f + fStep;
        if (f > fMax)
            f = f - (fMax - fMin);
        end
        phaseAccum =phaseAccum +f;
        samples(i+1)= exp(phaseAccum*1j)*ampl;
    end
end  
phaseAccum =     phaseAccum -floor(phaseAccum / (2 * pi)) * 2 * pi;
end