function [f, A_dB, A1, C, wyniki] = analizaFFTinterwal(nazwaPliku, f0, t0, B)
opoznienie = 0.1;
dlugosc = 1.0;
fMax = 5000;
progProminencji = 10;     
progPoziomu = -65;       
otoczeniePiku = 15;       
roznicaPoziomu = 15;     
szerokoscPasma = 10;    

if numel(f0) ~= 2 || ...
        any(~isfinite(f0(:))) || any(f0(:) <= 0)
    error('Podaj dwie dodatnie czestotliwosci nominalne.');
end
if nargin < 4 || isempty(B)
    B = [NaN NaN];
end
if numel(B) ~= 2 || any(isinf(B(:))) || any(B(:) < 0)
    error('Podaj dwa nieujemne wspolczynniki B lub NaN.');
end

[f0, kolejnosc] = sort(f0(:));
B = B(:);
B = B(kolejnosc);
if f0(1) == f0(2)
    error('Czestotliwosci nominalne musza byc rozne.');
end

[x, Fs] = audioread(nazwaPliku);
x = mean(x, 2);
fMax = min(fMax, Fs/2);
if any(f0 > fMax)
    error('Czestotliwosc podstawowa poza zakresem analizy.');
end

t_start = t0 + opoznienie;
t_koniec = t_start + dlugosc;
czasNagrania = length(x) / Fs;
if t_start < 0 || t_koniec > czasNagrania
    error('Wybrany fragment wykracza poza nagranie.');
end
i1 = round(t_start * Fs) + 1;
liczbaProbek = round(dlugosc * Fs);
i2 = i1 + liczbaProbek - 1;
if i2 > length(x)
    error('Za malo probek do analizy.');
end
fragment = x(i1:i2);

fragment = fragment - mean(fragment);

N = length(fragment);
w = hann(N);
X = fft(fragment .* w);
K = floor(N/2) + 1;
f = (0:K-1)' * Fs/N;
A = abs(X(1:K));
zakresC = (f >= 0) & (f <= fMax);
fWyk = f(zakresC);
AWyk = A(zakresC);

A_log = 20*log10(max(AWyk, realmin));
[~, indeksyPikow] = findpeaks(A_log, ...
    'MinPeakProminence', progProminencji);
if isempty(indeksyPikow)
    error('Nie wykryto maksimow widmowych.');
end
fPiki = fWyk(indeksyPikow);
APiki = AWyk(indeksyPikow);

A1 = zeros(2,1);
f1_zmierzona = zeros(2,1);
indeksyPodstawowych = zeros(2,1);
granica = sqrt(f0(1)*f0(2));
for k = 1:2
    tolerancja = max(5, 0.03*f0(k));
    zakres = abs(fPiki-f0(k)) <= tolerancja;
    if k == 1
        zakres = zakres & (fPiki < granica);
    else
        zakres = zakres & (fPiki >= granica);
    end
    indeksy = find(zakres);
    if isempty(indeksy)
        error('Nie wykryto maksimum w otoczeniu %.2f Hz.', ...
            f0(k));
    end
    [A1(k), pozycja] = max(APiki(indeksy));
    indeks = indeksy(pozycja);
    f1_zmierzona(k) = fPiki(indeks);
    indeksyPodstawowych(k) = indeksyPikow(indeks);
end
if any(A1 <= eps)
    error('Amplituda pierwszej skladowej jest zbyt mala.');
end

Aref = A1(1);
A_wzgl = A / Aref;
A_dB = 20*log10(max(A_wzgl, eps));
AWyk_dB = A_dB(zakresC);

f_C = f(zakresC);
A_C = A(zakresC);
if sum(A_C) <= eps
    error('Amplitudy sa zbyt male do obliczenia centroidu.');
end
C = sum(f_C .* A_C) / sum(A_C);

poziomyPikow = AWyk_dB(indeksyPikow);
poprawne = poziomyPikow >= progPoziomu;
for p = 1:length(indeksyPikow)
    sasiedztwo = ...
        abs(fWyk - fPiki(p)) <= otoczeniePiku;

    lokalneMaksimum = max(AWyk_dB(sasiedztwo));
    if lokalneMaksimum - poziomyPikow(p) > roznicaPoziomu
        poprawne(p) = false;
    end
end

poprawne = poprawne | ...
    ismember(indeksyPikow, indeksyPodstawowych);
indeksyPikow = indeksyPikow(poprawne);
fPiki = fWyk(indeksyPikow);
APiki_dB = AWyk_dB(indeksyPikow);

liczbaPikow = length(fPiki);
nalezy = false(liczbaPikow, 2);
numerySkladowych = NaN(liczbaPikow, 2);
for k = 1:2
    liczbaSkladowych = ceil(fMax/f1_zmierzona(k));
    for n = 1:liczbaSkladowych

        if n == 1
            indeks = find(indeksyPikow == ...
                indeksyPodstawowych(k), 1);
            nalezy(indeks,k) = true;
            numerySkladowych(indeks,k) = 1;
            continue;
        end

        if isnan(B(k))
            fPrzew = n * f1_zmierzona(k);
            tolerancja = max(3, 0.02*fPrzew);
        else
            fPrzew = n * f1_zmierzona(k) * ...
                sqrt((1+B(k)*n^2)/(1+B(k)));
            tolerancja = max(3, 0.005*fPrzew);
        end
        
        tolerancja = min(tolerancja, ...
            0.25*f1_zmierzona(k));
        if fPrzew - tolerancja > fMax
            break;
        end

        zakres = abs(fPiki - fPrzew) <= tolerancja;
        indeksy = find(zakres);
        if isempty(indeksy)
            continue;
        end

        [~, pozycja] = max(APiki_dB(indeksy));
        indeks = indeksy(pozycja);
        nalezy(indeks,k) = true;
        numerySkladowych(indeks,k) = n;
    end
end

nizszy = nalezy(:,1) & ~nalezy(:,2);
wyzszy = ~nalezy(:,1) & nalezy(:,2);
wspolne = nalezy(:,1) & nalezy(:,2);
pozostale = ~nalezy(:,1) & ~nalezy(:,2);

krawedzie = 0:szerokoscPasma:fMax;
if krawedzie(end) < fMax
    krawedzie(end+1) = fMax;
end
indeksyRys = [];
for k = 1:length(krawedzie)-1
    if k == length(krawedzie)-1
        zakresPasma = ...
            (fWyk >= krawedzie(k)) & ...
            (fWyk <= krawedzie(k+1));
    else
        zakresPasma = ...
            (fWyk >= krawedzie(k)) & ...
            (fWyk < krawedzie(k+1));
    end
    indeksy = find(zakresPasma);
    if isempty(indeksy)
        continue;
    end
    [~, indeksMax] = max(AWyk_dB(indeksy));
    indeksyRys(end+1,1) = indeksy(indeksMax);
end

oznaczane = nizszy | wyzszy | wspolne;
indeksyRys = unique([indeksyRys; ...
                     indeksyPikow(oznaczane)]);
fRys = fWyk(indeksyRys);
ARys = AWyk_dB(indeksyRys);

fioletowy    = [0.55 0.30 0.75];
rozowy       = [0.85 0.20 0.50];
niebieski    = [0.20 0.45 0.85];
pomaranczowy = [0.95 0.55 0.10];

figure('Color', 'w');
h1 = plot(fRys, ARys, '-', ...
    'Color', fioletowy, ...
    'LineWidth', 0.8);
hold on;

h2 = plot(fPiki(nizszy), APiki_dB(nizszy), ...
    'o', ...
    'Color', rozowy, ...
    'MarkerFaceColor', rozowy, ...
    'MarkerSize', 5);

h3 = plot(fPiki(wyzszy), APiki_dB(wyzszy), ...
    'o', ...
    'Color', niebieski, ...
    'MarkerFaceColor', niebieski, ...
    'MarkerSize', 5);

h4 = plot(fPiki(wspolne), APiki_dB(wspolne), ...
    'o', ...
    'Color', pomaranczowy, ...
    'MarkerFaceColor', pomaranczowy, ...
    'MarkerSize', 6);
hold off;
grid on;
xlabel('Częstotliwość f [Hz]');
ylabel('Względny poziom amplitudy A [dB]');
title(['Widmo FFT interwału: ', char(nazwaPliku)], ...
    'Interpreter', 'none');
legend([h1 h2 h3 h4], ...
    'Widmo FFT', ...
    'Składowe niższego dźwięku', ...
    'Składowe wyższego dźwięku', ...
    'Składowe potencjalnie wspólne', ...
    'Location', 'northeast');
xlim([0 fMax]);
gornaGranica = max(10, ...
    5*ceil((max(ARys)+3)/5));
ylim([-95 gornaGranica]);

przypisanie = repmat("Nieprzyporządkowane", ...
    liczbaPikow, 1);
przypisanie(nizszy) = "Niższy dźwięk";
przypisanie(wyzszy) = "Wyższy dźwięk";
przypisanie(wspolne) = "Oba szeregi";
wyniki = table( ...
    fPiki, ...
    APiki_dB, ...
    numerySkladowych(:,1), ...
    numerySkladowych(:,2), ...
    przypisanie, ...
    'VariableNames', { ...
    'Czestotliwosc_Hz', ...
    'Amplituda_dB', ...
    'Nr_skladowej_nizszego', ...
    'Nr_skladowej_wyzszego', ...
    'Przypisanie'});

fprintf('\nANALIZA INTERWALU: %s\n', nazwaPliku);
fprintf('\nNizszy dzwiek:\n');
fprintf('Czestotliwosc nominalna: %.2f Hz\n', f0(1));
fprintf('Czestotliwosc zmierzona: %.2f Hz\n', ...
    f1_zmierzona(1));
fprintf('Amplituda pierwszej skladowej: %.6f\n', A1(1));
fprintf('\nWyzszy dzwiek:\n');
fprintf('Czestotliwosc nominalna: %.2f Hz\n', f0(2));
fprintf('Czestotliwosc zmierzona: %.2f Hz\n', ...
    f1_zmierzona(2));
fprintf('Amplituda pierwszej skladowej: %.6f\n', A1(2));
fprintf('\nCentroid widmowy: %.2f Hz\n', C);
fprintf('\nLiczba maksimow nizszego dzwieku: %d\n', ...
    sum(nizszy));
fprintf('Liczba maksimow wyzszego dzwieku: %d\n', ...
    sum(wyzszy));
fprintf('Liczba maksimow potencjalnie wspolnych: %d\n', ...
    sum(wspolne));
fprintf('Liczba maksimow nieprzyporzadkowanych: %d\n', ...
    sum(pozostale));
fprintf('\nTabela przyporzadkowanych skladowych:\n');
disp(wyniki(oznaczane,:));
end
