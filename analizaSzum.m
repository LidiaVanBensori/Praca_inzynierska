function [f_szum, L_szum] = analizaSzum(nazwaPliku, tSzum, t0, A1)
[x, Fs] = audioread(nazwaPliku);
x = mean(x, 2);

dlugoscOkna = 1.0;  
liczbaOkien = 4;   
margines = 0.2;     
N = round(dlugoscOkna * Fs);
K = floor(N/2) + 1;

czasKoncaSzumu = tSzum + liczbaOkien * dlugoscOkna;
czasNagrania = length(x) / Fs;
if tSzum < 0 || czasKoncaSzumu > t0 - margines
    error('Wybrany fragment szumu jest zbyt blisko uderzenia.');
end
if czasKoncaSzumu > czasNagrania
    error('Fragment szumu wykracza poza długość nagrania.');
end
if ~isscalar(A1) || ~isfinite(A1) || A1 <= 0
    error('Amplituda odniesienia A1 musi być dodatnia.');
end

w = hann(N);
f_szum = (0:K-1)' * Fs/N;

sumaKwadratow = zeros(K, 1);

for k = 1:liczbaOkien
    tStart = tSzum + (k-1)*dlugoscOkna;
    i1 = round(tStart * Fs) + 1;
    i2 = i1 + N - 1;
    if i2 > length(x)
        error('Za mało próbek do analizy szumu.');
    end
    fragment = x(i1:i2);
    
    fragment = fragment - mean(fragment);
   
    X = fft(fragment .* w);
    
    A = abs(X(1:K));
    
    sumaKwadratow = sumaKwadratow + A.^2;
end

sredniKwadrat = sumaKwadratow / liczbaOkien;
A_szum = sqrt(sredniKwadrat);
A_wzgl = A_szum / A1;
L_szum = 20*log10(max(A_wzgl, eps));

fprintf('\nAnaliza szumu tła: %s\n', nazwaPliku);
fprintf('Początek analizy: %.2f s\n', tSzum);
fprintf('Koniec analizy: %.2f s\n', czasKoncaSzumu);
fprintf('Liczba uśrednionych fragmentów: %d\n', liczbaOkien);
fprintf('Długość pojedynczego fragmentu: %.2f s\n', dlugoscOkna);

figure;
plot(f_szum, L_szum, 'LineWidth', 1);
grid on;
xlabel('Częstotliwość f [Hz]');
ylabel('Względny poziom amplitudy [dB]');
title(['Uśrednione widmo szumu: ', nazwaPliku], ...
      'Interpreter', 'none');
xlim([0 5000]);
ylim([-120 40]);
end
