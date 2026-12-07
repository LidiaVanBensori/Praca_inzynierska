function [f, A_dB, A1, C, wyniki] = analizaFFTtrojdzwiek(nazwaPliku, f0, t0, B)
opoznienie = 0.1;
dlugosc = 1.0;
fMax = 5000;
progProminencji = 10;  
progPoziomu = -65;       
otoczeniePiku = 15;      
roznicaPoziomu = 15;    
szerokoscPasma = 10;     

if numel(f0) ~= 3 || ...
        any(~isfinite(f0(:))) || any(f0(:) <= 0)
    error('Podaj trzy dodatnie czestotliwosci nominalne.');
end

if nargin < 4 || isempty(B)
    B = [NaN NaN NaN];
end
if numel(B) ~= 3 || ...
        any(isinf(B(:))) || any(B(:) < 0)
    error('Podaj trzy nieujemne wspolczynniki B lub NaN.');
end

[f0, kolejnosc] = sort(f0(:));
B = B(:);
B = B(kolejnosc);
if any(diff(f0) <= 0)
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

A1 = zeros(3,1);
f1_zmierzona = zeros(3,1);
indeksyPodstawowych = zeros(3,1);

granica1 = sqrt(f0(1)*f0(2));
granica2 = sqrt(f0(2)*f0(3));
for k = 1:3
    tolerancja = max(5, 0.03*f0(k));
    zakres = abs(fPiki-f0(k)) <= tolerancja;
    switch k
        case 1
            zakres = zakres & ...
                (fPiki < granica1);
        case 2
            zakres = zakres & ...
                (fPiki >= granica1) & ...
                (fPiki < granica2);
        case 3
            zakres = zakres & ...
                (fPiki >= granica2);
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
nalezy = false(liczbaPikow, 3);
numerySkladowych = NaN(liczbaPikow, 3);
for k = 1:3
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

najnizszy = nalezy(:,1) & ...
            ~nalezy(:,2) & ...
            ~nalezy(:,3);

srodkowy = ~nalezy(:,1) & ...
            nalezy(:,2) & ...
            ~nalezy(:,3);

najwyzszy = ~nalezy(:,1) & ...
            ~nalezy(:,2) & ...
            nalezy(:,3);

wspolne2 = sum(nalezy, 2) == 2;

wspolne3 = sum(nalezy, 2) == 3;

wspolne = wspolne2 | wspolne3;

pozostale = sum(nalezy, 2) == 0;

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

oznaczane = najnizszy | srodkowy | ...
            najwyzszy | wspolne;
indeksyRys = unique([indeksyRys; ...
                     indeksyPikow(oznaczane)]);
fRys = fWyk(indeksyRys);
ARys = AWyk_dB(indeksyRys);

fioletowy    = [0.55 0.30 0.75];
rozowy       = [0.85 0.20 0.50];
niebieski    = [0.20 0.45 0.85];
zielony      = [0.20 0.65 0.35];
pomaranczowy = [0.95 0.55 0.10];

figure('Color', 'w');
h1 = plot(fRys, ARys, '-', ...
    'Color', fioletowy, ...
    'LineWidth', 0.8);
hold on;

h2 = plot(fPiki(najnizszy), APiki_dB(najnizszy), ...
    'o', ...
    'Color', rozowy, ...
    'MarkerFaceColor', rozowy, ...
    'MarkerSize', 5);

h3 = plot(fPiki(srodkowy), APiki_dB(srodkowy), ...
    'o', ...
    'Color', niebieski, ...
    'MarkerFaceColor', niebieski, ...
    'MarkerSize', 5);

h4 = plot(fPiki(najwyzszy), APiki_dB(najwyzszy), ...
    'o', ...
    'Color', zielony, ...
    'MarkerFaceColor', zielony, ...
    'MarkerSize', 5);

h5 = plot(fPiki(wspolne), APiki_dB(wspolne), ...
    'o', ...
    'Color', pomaranczowy, ...
    'MarkerFaceColor', pomaranczowy, ...
    'MarkerSize', 6);
hold off;
grid on;
xlabel('Częstotliwość f [Hz]');
ylabel('Względny poziom amplitudy A [dB]');
title(['Widmo FFT trójdźwięku: ', char(nazwaPliku)], ...
      'Interpreter', 'none');
legend([h1 h2 h3 h4 h5], ...
    'Widmo FFT', ...
    'Składowe najniższego dźwięku', ...
    'Składowe środkowego dźwięku', ...
    'Składowe najwyższego dźwięku', ...
    'Składowe potencjalnie wspólne', ...
    'Location', 'northeast');
xlim([0 fMax]);
gornaGranica = max(10, ...
    5*ceil((max(ARys)+3)/5));
ylim([-95 gornaGranica]);

przypisanie = repmat("Nieprzyporządkowane", ...
    liczbaPikow, 1);
przypisanie(najnizszy) = "Najniższy dźwięk";
przypisanie(srodkowy) = "Środkowy dźwięk";
przypisanie(najwyzszy) = "Najwyższy dźwięk";

przypisanie(nalezy(:,1) & nalezy(:,2) & ...
    ~nalezy(:,3)) = "Najniższy i środkowy";

przypisanie(nalezy(:,1) & ~nalezy(:,2) & ...
    nalezy(:,3)) = "Najniższy i najwyższy";

przypisanie(~nalezy(:,1) & nalezy(:,2) & ...
    nalezy(:,3)) = "Środkowy i najwyższy";

przypisanie(wspolne3) = "Wszystkie trzy szeregi";
wyniki = table( ...
    fPiki, ...
    APiki_dB, ...
    numerySkladowych(:,1), ...
    numerySkladowych(:,2), ...
    numerySkladowych(:,3), ...
    przypisanie, ...
    'VariableNames', { ...
    'Czestotliwosc_Hz', ...
    'Amplituda_dB', ...
    'Nr_skladowej_najnizszego', ...
    'Nr_skladowej_srodkowego', ...
    'Nr_skladowej_najwyzszego', ...
    'Przypisanie'});

fprintf('\nANALIZA TROJDZWIEKU: %s\n', nazwaPliku);
nazwy = {'Najnizszy dzwiek', ...
         'Srodkowy dzwiek', ...
         'Najwyzszy dzwiek'};
for k = 1:3
    fprintf('\n%s:\n', nazwy{k});
    fprintf('Czestotliwosc nominalna: %.2f Hz\n', ...
        f0(k));
    fprintf('Czestotliwosc zmierzona: %.2f Hz\n', ...
        f1_zmierzona(k));
    fprintf('Amplituda pierwszej skladowej: %.6f\n', ...
        A1(k));
    fprintf('Wzgledny poziom pierwszej skladowej: %.2f dB\n', ...
        20*log10(A1(k)/Aref));
end
fprintf('\nCentroid widmowy: %.2f Hz\n', C);
fprintf('\nLiczba maksimow najnizszego dzwieku: %d\n', ...
    sum(najnizszy));
fprintf('Liczba maksimow srodkowego dzwieku: %d\n', ...
    sum(srodkowy));
fprintf('Liczba maksimow najwyzszego dzwieku: %d\n', ...
    sum(najwyzszy));
fprintf('Liczba maksimow pasujacych do dwoch szeregow: %d\n', ...
    sum(wspolne2));
fprintf('Liczba maksimow pasujacych do trzech szeregow: %d\n', ...
    sum(wspolne3));
fprintf('Liczba maksimow nieprzyporzadkowanych: %d\n', ...
    sum(pozostale));
fprintf('\nTabela przyporzadkowanych skladowych:\n');
disp(wyniki(oznaczane,:));
end
