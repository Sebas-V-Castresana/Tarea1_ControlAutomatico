
clear; close all; clc;

% --- Planta del sistema ---
num_planta = [1 2];                        % Numerador:   (s+2)
den_planta = conv([1 1.5], conv([1 3],[1 5])); % Denominador: (s+1.5)(s+3)(s+5)
G = tf(num_planta, den_planta);
s = tf('s');

% --- Realimentación ---
H = 0.5;

% --- Precompensador ---
F = H; % Mitiga el efecto de realimentacion no unitaria

% --- Condiciones de transitorio deseadas ---
Mp   = 20;    % Sobreimpulso máximo (%)
Ts_des   = 0.55;  % Tiempo de estabilización deseado (segundos)
ess_des  = 0;     % Error de estado estacionario deseado (%)

% --- Calculo del punto de operacion ---
zeta_1  = sqrt((log(Mp/100)/pi)^2/(1+(log(Mp/100)/pi)^2));
wn_1    = 4 / (zeta_1 * Ts_des);
sigma_1 = zeta_1 * wn_1;
wd_1    = wn_1 * sqrt(1 - zeta_1^2);
angulo_salida1 = 180 - atand((sqrt(1-zeta_1^2)/zeta_1));
pd_1    = -sigma_1 + 1j*wd_1;

% Se ajusta levemente el valor del segundo punto de op.
pd_2 = -sigma_1 + 1j*15; % Se hizo arbitrariamente y se obtuvieron buenos
                         % resultados por lo que se mantuvo

% --- Polos a Cancelar ---
polo_cancelar_1 = -1.5; % Escogidos arbitrariamente
polo_cancelar_2 = -3;

function [C, Kc, polos_comp, ceros_comp, angulo_comp, datos_comp] = disenar_compensador(G, H, F, pd, polo_cancel, Mp, Ts_des)
    % Calcula el compensador de adelanto por método de cancelación de polos
    %
    % Entradas:
    %   G           - Función de transferencia de la planta
    %   H           - Ganancia de realimentación
    %   N           - Ganancia del precompensador
    %   pd          - Polo dominante deseado (complejo)
    %   polo_cancel - Polo de la planta a cancelar
    %
    % Salidas:
    %   C          - Función de transferencia del compensador
    %   Kc          - Ganancia del compensador
    %   polo_comp   - Polo del compensador
    %   cero_comp   - Cero del compensador
    %   angulo_comp - Ángulo que debe aportar el compensador
    %   datos_comp  - Resultados obtenidos con el compensador (Mp, Ts, Tr)
    s = tf('s');


    % --- Calculo del Compensador de Atraso (Lag) ---
    polo_lag = -0.001; % Escogido arbitrariamente
    Kp = abs(evalfr(G*H,0));
    relacion_mejora = 99 / Kp; % Aproximar lo mayor posible a 100%
    cero_lag = polo_lag * relacion_mejora;

    % Se arma controlador de atraso
    C_lag = (s-cero_lag)/(s-polo_lag); % No se calcula ganancia porque falta C_lead

    fprintf("--- Comepensador de Atraso (lag) --- \n")
    display(C_lag)

    % --- Calculo del Compensador de Adelanto (Lead) ---

    % Cero del compensador = cancela el polo seleccionado
    cero_lead = polo_cancel;
    
    % Polo del compensador

    % Método analítico resulto inefectivo en cálculos anteriores por lo que
    % se optó por probar múltiples valores de polo y escoger el mejor
    % resultado

    start = real(cero_lead) - 0.1; % Valor de inicio de la busqueda, se puede modificar
    stop = real(cero_lead) - 50; % Valor final de la busqueda, modificable
    samples = 500; % Cantidad de polos a probar

    posible_poles = linspace(start, stop, samples);

    C_lead = 1; % Se empieza con un compensador de ganancia unitaria
    best_eval = Inf; % Valor inicial de la puntuacion
    k_compensador = 1;
    datos_comp = [];

    % For para probar todos los polos
    for n = 1:length(posible_poles)
        test_pole = posible_poles(n);
        test_lead = (s-cero_lead)/(s-test_pole);

        % FT de lazo abierto
        test_L = H*G*C_lag*test_lead;

        % Obteniendo ganancia
        magnitud = abs(evalfr(test_L, pd));
        % Revisar que la magnitud no sea 0, para prevenir div/0
        if magnitud==0, continue % Se descarta el polo y se pasa al sig
        end
        k_test = 1/magnitud;

        % Evaluando la respuesta del sistema con compensador de prueba
        T_test = F*feedback(k_test*test_lead*C_lag*G,H);

        if ~all(real(pole(T_test)) < 0) % Revisar si parte real de polos es
            continue;                   % menor a 0 (sistema estable)
        end

        % Evaluando el sistema
        info_test = stepinfo(T_test);
        Mp_test = info_test.Overshoot;    % Solo se revisa el transitorio
        Ts_test = info_test.SettlingTime; % Porque C_lag corrige el ess
        Tr_test = info_test.RiseTime; % Solo se guarda por requisito

        % Func de evaluacion para el sistema
        % Corriendo el codigo se nota que el sistema tiene mayor facilidad
        % de llegar al Mp deseada por lo que se favorece el Ts en la func
        evaluacion = max(0, Mp_test - Mp) + 4*max(0, Ts_test - Ts_des);
        % Entre ~= 0 es un mejor resultado
        if evaluacion < best_eval
            best_eval = evaluacion;
            datos_comp = [Mp_test, Ts_test, Tr_test];
            k_compensador = k_test;
            polo_lead = test_pole;
            C_lead = k_test*test_lead; % Al obtener un mejor compensador
        end                            % Se sustituye el actual

        if evaluacion==0
            break; % Si se encuentra el compensador perfecto se termina
        end

    end % END For

    % Display de C_lead
    fprintf("--- Compensador de Adelanto (lead) ---\n")
    C_lead = zpk(C_lead);
    display(C_lead)

    % Con el compensador encontrado se devuelve lo requerido
    C = C_lead*C_lag;
    Kc = k_compensador;
    polos_comp = [polo_lead, polo_lag];
    ceros_comp = [cero_lead, cero_lag];
    angulo_comp = angle(evalfr(C, pd))*180/pi;

end % END Func

% --- Compensadores ---
[C1, k1, polos1, ceros1, angulo1, datos_comp1] = disenar_compensador(G, H, F, pd_1, polo_cancelar_1, Mp, Ts_des);
[C2, k2, polos2, ceros2, angulo2, datos_comp2] = disenar_compensador(G, H, F, pd_2, polo_cancelar_2, Mp, Ts_des);
[C3, k3, polos3, ceros3, angulo3, datos_comp3] = disenar_compensador(G, H, F, pd_1, polo_cancelar_2, Mp, Ts_des);
[C4, k4, polos4, ceros4, angulo4, datos_comp4] = disenar_compensador(G, H, F, pd_2, polo_cancelar_1, Mp, Ts_des);

% --- Sistemas Finales ---
T1 = F*feedback(C1*G, H);
T2 = F*feedback(C2*G, H);
T3 = F*feedback(C3*G, H);
T4 = F*feedback(C4*G, H);

% --- Graficas Solicitadas

% LGR sin compensador
figure('Name', 'LGR del Sistema sin Compensar')
L = G*H;
rlocus(L)
hold on
title("")
xline(-sigma_1, 'k--') % Lin vertical para Ts_des
% Lineas para Mp_des
r = linspace(0, 45, 50);
x = r*cosd(angulo_salida1);
y = r*sind(angulo_salida1);
plot(x, y, 'k--', 'LineWidth', 2)
plot(x, -y, 'k--', 'LineWidth', 2)
% Shading el area de las curvas
x2 = [x-sigma_1, fliplr(x-sigma_1)];
y2 = [y+wd_1, fliplr(-y-wd_1)];
fill(x2, y2, 'y', 'FaceAlpha' , 0.2) % Disminuye el color para mejor visual
xlim([-15, 1]);
ylim([-25, 25]);
% Plots de los polos deseados
plot(pd_1, 'x')
plot(pd_2, 'x')
hold off

% --- Escalones ---

% Obteniendo respuestas, no se hace step porque no deja modificar los
% linewidth para que se vean mejor
[step1, t1] = step(T1, 2.5);
[step2, t2] = step(T2, 2.5);
[step3, t3] = step(T3, 2.5);
[step4, t4] = step(T4, 2.5);

% Plots
figure('Name', "Respuesta al escalón de los 4 Sistemas")
hold on
plot(t1, step1, 'LineWidth', 1.5, 'DisplayName', 'Controlador 1', "Color", "b")
plot(t2, step2, 'LineWidth', 1.5, 'DisplayName', 'Controlador 2', "Color", "r")
plot(t3, step3, 'LineWidth', 1.5, 'DisplayName', 'Controlador 3', "Color", "g")
plot(t4, step4, 'LineWidth', 1.5, 'DisplayName', 'Controlador 4', "Color", "m")
legend()
xlabel("Tiempo (s)")
grid("on")
hold off

figure('Name', 'Respuesta al escalón del Sistema 1')
plot(t1, step1, 'LineWidth', 1.5, 'DisplayName', 'Controlador 1', "Color", "b")
grid("on")
xlabel("Tiempo (s)")

figure('Name', 'Respuesta al escalón del Sistema 2')
plot(t2, step2, 'LineWidth', 1.5, 'DisplayName', 'Controlador 2', "Color", "r")
grid("on")
xlabel("Tiempo (s)")

figure('Name', 'Respuesta al escalón del Sistema 3')
plot(t3, step3, 'LineWidth', 1.5, 'DisplayName', 'Controlador 3', "Color", "g")
grid("on")
xlabel("Tiempo (s)")

figure('Name', 'Respuesta al escalón del Sistema 4')
plot(t4, step4, 'LineWidth', 1.5, 'DisplayName', 'Controlador 4', "Color", "m")
grid("on")
xlabel("Tiempo (s)")

% --- Resumen de los resultados ---
fprintf("\n---------------------------------------------------Resultados Finales---------------------------------------------------\n")
disp("Sistema | Tr (s) | Ts (s) | Mp (%) | Ess (%) | Ceros Compensador (lead, lag) | Polos Compensador (lead, lag) | Ganancia")
fprintf("   1    |  %3.2f  | %3.2f   | %4.2f  | %3.2f    |        %3.2f, %3.2f           |         %3.2f, %5.4f        |  %6.2f \n", datos_comp1(3), datos_comp1(2), datos_comp1(1), (abs(1-dcgain(T1)) * 100), ceros1(1), ceros1(2), polos1(1), polos1(2), k1)
fprintf("   2    |  %3.2f  | %3.2f   | %4.2f  | %3.2f    |        %3.2f, %3.2f           |         %3.2f, %5.4f       |  %6.2f \n", datos_comp2(3), datos_comp2(2), datos_comp2(1), (abs(1-dcgain(T2)) * 100), ceros2(1), ceros2(2), polos2(1), polos2(2), k2)
fprintf("   3    |  %3.2f  | %3.2f   | %4.2f  | %3.2f    |        %3.2f, %3.2f           |         %3.2f, %5.4f        |  %6.2f \n", datos_comp3(3), datos_comp3(2), datos_comp3(1), (abs(1-dcgain(T3)) * 100), ceros3(1), ceros3(2), polos3(1), polos3(2), k3)
fprintf("   4    |  %3.2f  | %3.2f   | %4.2f  | %3.2f    |        %3.2f, %3.2f           |         %3.2f, %5.4f        |  %6.2f \n", datos_comp4(3), datos_comp4(2), datos_comp4(1), (abs(1-dcgain(T4)) * 100), ceros4(1), ceros4(2), polos4(1), polos4(2), k4)
disp("------------------------------------------------------------------------------------------------------------------------")


