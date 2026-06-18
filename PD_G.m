% ==========================================================
%% === Actividad 01 - Dinámica y control de manipuladores ===
% =========== Karina Fernanda Maldonado Murillo ============
% ============= Brisa Itzel Reyes Castro ===================
% ============= Josué Aldemar Garduño Gómez ================
% ==========================================================
%% == CONTROLADOR PD CON COMPENSACIÓN GRAVITACIONAL ==

function sal = PD_G(v)
    global KpPDg KdPDg

    %% == Entradas desde Simulink ==
    q   = [v(1); v(2)];   % posición articular actual
    qp  = [v(3); v(4)];   % velocidad articular actual
    t   = v(5);           % tiempo actual

    %% ==== Validación de entradas ====
    if any(~isfinite([q; qp; t])) || ~isreal([q; qp; t])
        sal = zeros(6,1);
        return;
    end

    %% === Definición de trayectoria triangular (3 segmentos) ===
    P = [0.30, 0.10;
         0.40, 0.30;
         0.30, 0.20];
    tf_segmento = 2.5;  % Duración por segmento

    %% -- Matriz para polinomio de 5° orden --
    Tmat = [1  0             0             0              0              0;
            0  1             0             0              0              0;
            0  0             2             0              0              0;
            1  tf_segmento   tf_segmento^2 tf_segmento^3  tf_segmento^4  tf_segmento^5;
            0  1             2*tf_segmento 3*tf_segmento^2 4*tf_segmento^3 5*tf_segmento^4;
            0  0             2             6*tf_segmento  12*tf_segmento^2 20*tf_segmento^3];

    %% -- Calcular coeficientes en X e Y para cada segmento --
    Acoefs = zeros(6,3);
    Bcoefs = zeros(6,3);
    for i = 1:3
        i_next = mod(i,3) + 1;
        x_i = P(i,1);  y_i = P(i,2);
        x_f = P(i_next,1);  y_f = P(i_next,2);

        Ax = [x_i; 0; 0; x_f; 0; 0];
        Ay = [y_i; 0; 0; y_f; 0; 0];

        Acoefs(:, i) = Tmat \ Ax;
        Bcoefs(:, i) = Tmat \ Ay;
    end

    %% === Repetir trayectoria en bucle ===
    tiempo_total_triangulo = 3 * tf_segmento;
    t_mod = mod(t, tiempo_total_triangulo);  % Tiempo dentro del ciclo actual

    %% -- Determinar el segmento y tiempo dentro del segmento --
    if t_mod <= tf_segmento
        seg = 1; tau_seg = t_mod;
    elseif t_mod <= 2*tf_segmento
        seg = 2; tau_seg = t_mod - tf_segmento;
    else
        seg = 3; tau_seg = t_mod - 2*tf_segmento;
    end

    %% == Evaluar polinomios (polyval) ==
    A = Acoefs(:, seg);
    B = Bcoefs(:, seg);
    xd  = polyval(flip(A'), tau_seg);
    yd  = polyval(flip(B'), tau_seg);

    dA  = polyder(flip(A'));
    dB  = polyder(flip(B'));
    xdp = polyval(dA, tau_seg);
    ydp = polyval(dB, tau_seg);

    Xd  = [xd; yd];
    Xdp = [xdp; ydp];

    %% == Cinemática inversa (qd) ==
    qd = CINE_INV(Xd);
    if any(~isfinite(qd)) || ~isreal(qd)
        sal = zeros(6,1);
        return;
    end

    %% == Jacobiano inverso para la velocidad qdp ==
    J = Ja(qd);
    if size(J,1)~=2 || size(J,2)~=2 || abs(det(J))<1e-9
        sal = zeros(6,1);
        return;
    end
    iJ  = inv(J);
    qdp = iJ * Xdp;

    if any(~isfinite(qdp)) || ~isreal(qdp)
        sal = zeros(6,1);
        return;
    end

    %% == Errores (definición) ==
    e  = q  - qd;    % error de posición
    ep = qp - qdp;   % error de velocidad

    %% == Ley de control PD con compensación gravitacional ==
    Gq = G(q);                         % torque gravitacional
    tau = -KpPDg*e - KdPDg*ep + Gq;    % torque total

    %% === Saturación por cada articulación ===
    tau(1) = max(min(tau(1),  15), -15);
    tau(2) = max(min(tau(2),  10), -10);

    %% == Salida: [tau(1); tau(2); Xd(1); Xd(2); qd(1); qd(2)] ==
    sal = [tau; Xd; qd];
end
