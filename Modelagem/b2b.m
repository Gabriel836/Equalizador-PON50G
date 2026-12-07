%% Simulação de Transmissor TWDM 50G/lambda (Efeitos Lineares) — B2B com perda de ODN emulada
% Pontos importantes
%   (1) Filtros Bessel com -3 dB EXATO em f3dB (besself do MATLAB usa normalização
%       de fase: o -3 dB fica em ~0,66*Wo) + pré-distorção de frequência na bilinear;
%   (2) Banda do Tx (40 GHz, provisória) separada da banda do Rx (0,75*Rb = 37,3 GHz);
%   (3) lambda de referência = 1342 nm (downstream da G.9804.3: 1340-1344 nm);
%   (4) P_ASE calculado a partir de nsp, G, h*nu e Fs;
%   (5) Perda da ODN emulada antes do SOA: 17 e 32 dB (classe C+, Tabela 6-1);
%   (6) Olho centrado (compensa o atraso de grupo Tx+Rx) e eixo de tempo exato;
%   (7) Deslocamentos WDM ajustados à grade da FFT; fase óptica aleatória por canal.
clear; clc; close all;
rng(42);                                   % Semente fixa

%% 1. Parâmetros base
Rb  = 49.7664e9;                           % Taxa nominal de bits (G.9804.3)
Tb  = 1 / Rb;
SpB = 16;                                  % Amostras por bit
Fs  = Rb * SpB;                            % Freq. de amostragem (~796,26 GHz)
N_bits     = 4000;
N_amostras = N_bits * SpB;                 % 64000 = 2^9 * 5^3
t = (0 : N_amostras - 1) / Fs;             % Vetor de tempo (s)
f_vetor = (-N_amostras/2 : N_amostras/2 - 1) * (Fs / N_amostras); % Eixo FFT (DC em N/2+1)

ER_dB     = 7;
P_med_dBm = 8.5;
P_med_mW  = 10^(P_med_dBm / 10);
ER_lin    = 10^(ER_dB / 10);
P0 = (2 * P_med_mW) / (ER_lin + 1);        % ~2,355 mW
P1 = P0 * ER_lin;                          % ~11,804 mW

%% 2. Parâmetros TWDM (espaçamento e filtragem óptica)
Delta_f = 100e9;                           % Espaçamento entre canais (grade 100 GHz)
df_bin  = Fs / N_amostras;
Delta_f = round(Delta_f / df_bin) * df_bin;

BW_opt    = 75e9;                          % Banda -3 dB do demux/AWG
Ordem_Opt = 4;                             % Ordem m do super-gaussiano
BW_obpf   = 60e9;                          % Banda -3 dB do OBPF (gaussiano, m = 1)

perdas_ODN_dB = [17 32];                   % Classe C+: 17 a 32 dB (Tabela 6-1 da G.9804.3)

%% 3. Filtros elétricos Bessel-Thomson de 4ª ordem (Tx e Rx)
% besself(4,Wo) do MATLAB: -3 dB em ~0,66*Wo. O fator abaixo leva o -3 dB a Wo.
K_delay      = 2.113917675;                % w(-3 dB) do Bessel 4ª ordem com atraso unitário
fator_bessel = 105^(1/4) / K_delay;        % ~1,5143

f3db_tx = 40e9;                            % Banda do Tx (decisão de projeto, provisória)
f3db_rx = 0.75 * Rb;                       % ~37,32 GHz (PIN+TIA, sem equalizador; decisão de projeto)

[b_tx, a_tx] = projetar_bessel4(f3db_tx, Fs, fator_bessel);
[b_rx, a_rx] = projetar_bessel4(f3db_rx, Fs, fator_bessel);

% Atraso de grupo total Tx+Rx (em amostras) para centralizar o olho
tau_tx       = K_delay / (2 * pi * f3db_tx);
tau_rx       = K_delay / (2 * pi * f3db_rx);
atraso_total = round((tau_tx + tau_rx) * Fs);

%% 4. Parâmetros do SOA e ruído ASE (campo escalar, 1 polarização)
Ganho_dB = 15;
G_lin    = 10^(Ganho_dB / 10);
NF_dB    = 7.5;
NF_lin   = 10^(NF_dB / 10);
nsp      = (NF_lin * G_lin - 1) / (2 * (G_lin - 1));

h_planck   = 6.62607015e-34;
c_luz      = 299792458;
lambda_ref = 1342e-9;                      % Downstream G.9804.3: 1340-1344 nm
hnu        = h_planck * c_luz / lambda_ref;
P_ase_mW   = nsp * (G_lin - 1) * hnu * Fs * 1e3;       % banda do ruído Bo = Fs

%% 5. Geração dos 3 canais (campo óptico E = sqrt(P), P em mW)
P_tx_centro = gerar_sinal_nrz(N_bits, SpB, P0, P1, b_tx, a_tx);
P_tx_esq    = gerar_sinal_nrz(N_bits, SpB, P0, P1, b_tx, a_tx);
P_tx_dir    = gerar_sinal_nrz(N_bits, SpB, P0, P1, b_tx, a_tx);
E_tx_centro = sqrt(max(P_tx_centro, 0));
E_tx_esq    = sqrt(max(P_tx_esq, 0));
E_tx_dir    = sqrt(max(P_tx_dir, 0));

% Multiplexação WDM (domínio complexo), fases ópticas aleatórias nos vizinhos
E_wdm = E_tx_centro + ...
        E_tx_esq .* exp(-1i * (2*pi*Delta_f*t + 2*pi*rand)) + ...
        E_tx_dir .* exp( 1i * (2*pi*Delta_f*t + 2*pi*rand));

canais_freq = [-Delta_f, 0, Delta_f];
nomes_canais = {'Canal Esquerdo (-100 GHz)', 'Canal Central (0 Hz)', 'Canal Direito (+100 GHz)'};

%% 6. Diagnóstico
fprintf('--- Diagnóstico ---\n');
fprintf('P0 = %.3f mW | P1 = %.3f mW\n', P0, P1);
fprintf('Bessel Tx: alvo %.2f GHz -> medido %.2f GHz\n', f3db_tx/1e9, banda_3dB(b_tx, a_tx, Fs)/1e9);
fprintf('Bessel Rx: alvo %.2f GHz -> medido %.2f GHz\n', f3db_rx/1e9, banda_3dB(b_rx, a_rx, Fs)/1e9);
fprintf('Atraso total Tx+Rx = %d amostras (%.1f ps)\n', atraso_total, atraso_total/Fs*1e12);
fprintf('nsp = %.3f | hv = %.3e J | P_ASE (banda Fs) = %.3e W\n', nsp, hnu, P_ase_mW*1e-3);
B_ref = c_luz * 0.1e-9 / lambda_ref^2;     % 0,1 nm em Hz na lambda_ref (~16,65 GHz a 1342 nm)
for p = 1:numel(perdas_ODN_dB)
    P_soa_in = P_med_mW * 10^(-perdas_ODN_dB(p)/10);
    OSNR_dB  = 10*log10(P_soa_in * G_lin / (P_ase_mW * B_ref / Fs));
    fprintf('ODN %2d dB: entrada do SOA = %.1f dBm | OSNR (0,1 nm, 1 pol.) = %.1f dB\n', ...
            perdas_ODN_dB(p), P_med_dBm - perdas_ODN_dB(p), OSNR_dB);
end

%% 7. Parâmetros do diagrama de olho
N_descarte = 100;                          % Bits descartados (transitório dos IIR)
tempo_ps   = ((-SpB : SpB - 1) / Fs) * 1e12;   % Eixo exato: 2 UI, t = 0 no instante ótimo

%% 8. Demux -> SOA -> OBPF -> PIN -> Bessel Rx, olho por canal e por perda de ODN
for p = 1:numel(perdas_ODN_dB)
    Perda_ODN_dB = perdas_ODN_dB(p);
    E_wdm_rx = E_wdm * 10^(-Perda_ODN_dB / 20);   % Atenuador emulando a ODN

    for k = 1:3
        freq = canais_freq(k);

        % 1) Demultiplexação óptica (AWG super-gaussiano; H real : fase zero)
        H_optico = exp(-0.5 * log(2) * ((f_vetor - freq) / (BW_opt / 2)).^(2 * Ordem_Opt));
        E_rx = ifft(ifftshift(fftshift(fft(E_wdm_rx)) .* H_optico));

        % 2) SOA: ganho + ASE (AWGN complexo, variância total = P_ase_mW)
        Ruido_ASE = sqrt(P_ase_mW / 2) * (randn(1, N_amostras) + 1i * randn(1, N_amostras));
        E_soa = E_rx * sqrt(G_lin) + Ruido_ASE;

        % 3) OBPF (gaussiano, 1ª ordem)
        H_obpf = exp(-0.5 * log(2) * ((f_vetor - freq) / (BW_obpf / 2)).^2);
        E_pre_pin = ifft(ifftshift(fftshift(fft(E_soa)) .* H_obpf));

        % 4) Fotodetecção (lei quadrática, R = 1 A/W normalizado: mA = mW) + Bessel Rx
        Potencia_Recebida = abs(E_pre_pin).^2;
        Sinal_Final = filter(b_rx, a_rx, Potencia_Recebida);

        % 5) Olho centrado
        matriz_olho = montar_olho(Sinal_Final, SpB, atraso_total, N_descarte, N_amostras);

        figure('Name', sprintf('%s — ODN %d dB', nomes_canais{k}, Perda_ODN_dB), 'Color', 'w');
        plot(tempo_ps, matriz_olho, 'Color', [0 0.4470 0.7410 0.3], 'LineWidth', 0.5);
        grid on;
        title(sprintf('%s — perda da ODN: %d dB', nomes_canais{k}, Perda_ODN_dB), 'FontSize', 12);
        xlabel('Tempo (ps)', 'FontSize', 11, 'FontWeight', 'bold');
        ylabel('Potência (mW)', 'FontSize', 11, 'FontWeight', 'bold');
        xlim([tempo_ps(1), tempo_ps(end)]);
    end
end

%% ======================== FUNÇÕES LOCAIS ========================
function [b_dig, a_dig] = projetar_bessel4(f3db, Fs, fator)
    % Bessel 4ª ordem digital com -3 dB exato em f3db (pré-distorção em fc)
    fc = f3db / Fs;
    [b_ana, a_ana] = besself(4, 2 * pi * fc * fator);
    [b_dig, a_dig] = bilinear(b_ana, a_ana, 1, fc);
end

function P_sinal = gerar_sinal_nrz(N_bits, SpB, P0, P1, b_tx, a_tx)
    % NRZ-OOK aleatório equiprovável em mW, com banda finita do Tx
    bits    = randi([0, 1], 1, N_bits);
    P_ideal = P0 + (P1 - P0) * repelem(bits, SpB);
    P_sinal = filter(b_tx, a_tx, P_ideal);
end

function M = montar_olho(sinal, SpB, atraso, N_descarte, N_amostras)
    idx_inicio = N_descarte * SpB + atraso - SpB/2 + 1;
    N_tracos   = min(1000, floor((N_amostras - idx_inicio + 1 - 2*SpB - N_descarte*SpB) / SpB) + 1);
    M = zeros(2 * SpB, N_tracos);
    for n = 0 : N_tracos - 1
        pos = idx_inicio + n * SpB;
        M(:, n + 1) = sinal(pos : pos + 2*SpB - 1);
    end
end

function f3 = banda_3dB(b, a, Fs)
    % Primeira frequência em que H cai abaixo de -3 dB
    [H, f] = freqz(b, a, 2^16, Fs);
    idx = find(abs(H) < 1/sqrt(2), 1, 'first');
    f3  = f(idx);
end