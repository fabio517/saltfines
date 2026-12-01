# Verificacao do caso base consistente (TC-B)

Gerado por `analisa_verificacao.py` a partir de `resultados/`. Instante de referencia: 10 PVI.

## 1. Identidade do flash

Erro maximo em 2·10^4 estados: 2.22e-16 (constantes do caso padrao); 2.22e-16 (legado).

## 2. Balancos do TC-B (1000 celulas)

| PVI | erro de sal | erro de finos | defeito de agua | poro liquido | D | sigma_f | phi c_f | sigma_s | CO2 em excesso | resto |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.25 | -2.84e-15 | 7.77e-15 | -2.871 % | -2.822 % | +0.482 % | 3.303 % | 0.0491 % | 0.000 % | 0.0000 % | -1.7e-15 |
| 0.5 | 2.42e-13 | -3.93e-14 | -2.655 % | -2.654 % | +1.148 % | 3.798 % | 0.0059 % | 0.004 % | 0.0002 % | 2.3e-13 |
| 1 | 2.44e-13 | -3.92e-14 | -2.459 % | -2.465 % | +1.772 % | 4.229 % | 0.0030 % | 0.008 % | 0.0009 % | 2.3e-13 |
| 2 | 2.49e-13 | -3.93e-14 | -2.562 % | -2.585 % | +2.070 % | 4.634 % | 0.0015 % | 0.020 % | 0.0040 % | 2.3e-13 |
| 3 | 2.52e-13 | -3.90e-14 | -2.756 % | -2.794 % | +2.100 % | 4.862 % | 0.0011 % | 0.032 % | 0.0080 % | 2.3e-13 |
| 5 | 2.69e-13 | -3.86e-14 | -3.048 % | -3.124 % | +2.087 % | 5.151 % | 0.0007 % | 0.060 % | 0.0167 % | 2.3e-13 |
| 7.5 | 2.85e-13 | -3.84e-14 | -3.298 % | -3.417 % | +2.066 % | 5.392 % | 0.0005 % | 0.092 % | 0.0278 % | 2.3e-13 |
| 10 | 3.05e-13 | -3.82e-14 | -3.490 % | -3.657 % | +2.048 % | 5.577 % | 0.0004 % | 0.128 % | 0.0393 % | 2.3e-13 |

Maximo |erro de sal| nas amostras: 3.05e-13; |erro de finos|: 3.93e-14; fecho phi = phi0 + D - sigma_f - sigma_s: 5.6e-17; maximo |defeito - (D - sigma_f - phi c_f + CO2 em excesso)|: 2.3e-13.

## 3. Limite tau_s -> 0 (10 PVI)

| tau_s | l_cry | solido | fracao suspensa | centroide - x_D | x_D | skin | K_glob | A max | passos |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 6.667 | 0.03457 | 1.03e-04 | -1.582 | 3.127 | 77.74 | 0.09318 | 1.36e-04 | 15005 |
| 0.5 | 1.667 | 0.03578 | 1.91e-04 | -1.609 | 3.207 | 78.73 | 0.09279 | 2.64e-04 | 15005 |
| 0.2 | 0.667 | 0.03583 | 2.19e-08 | -1.620 | 3.220 | 78.86 | 0.09274 | 3.05e-08 | 15005 |
| 0.1 | 0.333 | 0.03583 | 2.69e-14 | -1.625 | 3.225 | 78.88 | 0.09273 | 3.74e-14 | 15005 |
| 0.02 | 0.067 | 0.03583 | 2.24e-21 | -1.628 | 3.228 | 78.90 | 0.09272 | 3.12e-21 | 15009 |

## 4. Refino conjunto: cinetica base, dt = 8/N

| celulas | dt | K 1 | s 1 | K 3 | s 3 | K 5 | s 5 | K 10 | s 10 | passos | min |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 150 | 0.05333 | 0.13225 | 29.966 | 0.11421 | 46.369 | 0.10592 | 57.904 | 0.09393 | 78.080 | 5645 | 6.7 |
| 300 | 0.02667 | 0.13197 | 30.085 | 0.11421 | 45.271 | 0.10595 | 56.480 | 0.09318 | 78.730 | 11283 | 17.0 |
| 600 | 0.01333 | 0.13137 | 32.484 | 0.11383 | 46.274 | 0.10558 | 57.127 | 0.09281 | 78.991 | 22521 | 26.8 |
- PVI 1: K ordem -1.090 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s ordem -4.333 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s_ap ordem -2.985; x_D ordem 6.665
- PVI 3: K ordem -6.774 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s ordem 0.131 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s_ap ordem -0.185; x_D ordem 2.815
- PVI 5: K ordem -3.519 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s ordem 1.139 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s_ap ordem 1.067; x_D ordem 3.750
- PVI 10: K ordem 0.979 (monotona True, extrap. 0.09242, incerteza do nivel 1 +1.63 %); s ordem 1.313 (monotona True, extrap. 79.168, incerteza do nivel 1 -1.37 %); s_ap ordem 1.548; x_D ordem -2.812

## 4. Refino conjunto: cinetica lenta, dt = 8/N

| celulas | dt | K 1 | s 1 | K 3 | s 3 | K 5 | s 5 | K 10 | s 10 | passos | min |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 150 | 0.05333 | 0.13590 | 24.395 | 0.11763 | 37.720 | 0.10951 | 46.344 | 0.09833 | 60.507 | 5645 | 5.5 |
| 300 | 0.02667 | 0.13562 | 24.399 | 0.11760 | 36.877 | 0.10954 | 45.225 | 0.09776 | 60.808 | 11283 | 13.2 |
| 600 | 0.01333 | 0.13501 | 26.687 | 0.11726 | 37.711 | 0.10956 | 44.600 | 0.09783 | 60.011 | 22521 | 26.2 |
- PVI 1: K ordem -1.126 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s ordem -9.180 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s_ap ordem -6.021; x_D ordem 7.656
- PVI 3: K ordem -3.695 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s ordem 0.014 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s_ap ordem -0.229; x_D ordem 3.639
- PVI 5: K ordem 0.215 (monotona True, extrap. 0.10971, incerteza do nivel 1 -0.18 %); s ordem 0.841 (monotona True, extrap. 43.811, incerteza do nivel 1 +5.78 %); s_ap ordem 0.813; x_D ordem -0.461
- PVI 10: K ordem 3.011 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s ordem -1.406 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s_ap ordem -1.397; x_D ordem -0.130

## 4. Refino conjunto: caso base, dt = 20/N

| celulas | dt | K 1 | s 1 | K 3 | s 3 | K 5 | s 5 | K 10 | s 10 | passos | min |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1000 | 0.02 | 0.13126 | 32.759 | 0.11391 | 45.710 | 0.10560 | 56.796 | 0.09274 | 78.856 | 15005 | 22.0 |
| 2000 | 0.01 | 0.13111 | 33.185 | 0.11380 | 45.919 | 0.10561 | 56.517 | 0.09276 | 78.554 | 30005 | 44.6 |
| 4000 | 0.005 | 0.13104 | 33.372 | 0.11377 | 45.986 | 0.10564 | 56.331 | 0.09287 | 78.163 | 60002 | 105.7 |
- PVI 1: K ordem 1.070 (monotona True, extrap. 0.13098, incerteza do nivel 1 +0.22 %); s ordem 1.188 (monotona True, extrap. 33.518, incerteza do nivel 1 -2.26 %); s_ap ordem 1.212; x_D ordem 0.384
- PVI 3: K ordem 1.356 (monotona True, extrap. 0.11374, incerteza do nivel 1 +0.15 %); s ordem 1.653 (monotona True, extrap. 46.017, incerteza do nivel 1 -0.67 %); s_ap ordem 1.689; x_D ordem -3.655
- PVI 5: K ordem -0.671 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s ordem 0.588 (monotona True, extrap. 55.962, incerteza do nivel 1 +1.49 %); s_ap ordem 0.578; x_D ordem -0.705
- PVI 10: K ordem -2.231 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s ordem -0.378 (monotona False, extrap. nan, incerteza do nivel 1 +nan %); s_ap ordem -0.272; x_D ordem -1.102

## 5. Teto do passo de tempo (200 celulas, 10 PVI)

| dt_max | K_glob | skin | s_ap | x_D | passos | cortes | its/passo | its total | min |
|---|---|---|---|---|---|---|---|---|---|
| 0.08 | 0.09321 | 79.459 | 3.2782 | 3.196 | 3768 | 1 | 2.64 | 9942 | 5.0 |
| 0.04 | 0.09321 | 79.445 | 3.2768 | 3.197 | 7524 | 0 | 2.16 | 16252 | 7.7 |
| 0.02 | 0.09321 | 79.442 | 3.2764 | 3.198 | 15003 | 0 | 2.09 | 31287 | 14.1 |
| 0.01 | 0.09320 | 79.444 | 3.2764 | 3.198 | 30001 | 0 | 2.04 | 61302 | 27.9 |

Variacao entre os extremos: K_glob 0.011 %, skin 0.021 % (relativas ao menor teto).
