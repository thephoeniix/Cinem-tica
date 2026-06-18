% ==========================================================
%% === Actividad 01 - Dinámica y control de manipuladores ===
% =========== Karina Fernanda Maldonado Murillo ============
% ============= Brisa Itzel Reyes Castro ===================
% ============= Josué Aldemar Garduño Gómez ================
% ==========================================================
%% ================== CONTROLADOR PID ======================

function sal = PID(v)
    global KpPID KiPID KdPID

    %% === ENTRADAS DESDE SIMULINK ===
    q   = [v(1); v(2)];       % Posición articular actual
    qp  = [v(3); v(4)];       % Velocidad articular actual
    t   = v(5);               % Tiempo actual
    Ie  = [v(6); v(7)];       % Integral del error

    %% === VALIDACIÓN DE ENTRADAS ===
    if any(~isfinite([q; qp; t; Ie])) || ~isreal([q; qp; t; Ie])
        sal = zeros(8,1);
        return;
    end

    %% === DEFINICIÓN DE LA TRAYECTORIA TRIANGULAR (3 SEGMENTOS) ===
    P = [0.30, 0.10;
         0.40, 0.30;
         0.30, 0.20];            % Puntos (x,y) de la trayectoria
    tf_segmento = 2.5;           % Tiempo por segmento

    %% === MATRIZ PARA POLINOMIOS DE 5° ORDEN ===
    Tmat = [1 0 0 0 0 0;
            0 1 0 0 0 0;
            0 0 2 0 0 0;
            1 tf_segmento tf_segmento^2 tf_segmento^3 tf_segmento^4 tf_segmento^5;
            0 1 2*tf_segmento 3*tf_segmento^2 4*tf_segmento^3 5*tf_segmento^4;
            0 0 2 6*tf_segmento 12*tf_segmento^2 20*tf_segmento^3];

    %% === CÁLCULO DE COEFICIENTES DE POLINOMIOS PARA CADA SEGMENTO ===
    Acoefs = zeros(6,3); Bcoefs = zeros(6,3);
    for i = 1:3
        i_next = mod(i,3) + 1;
        Ax = [P(i,1); 0; 0; P(i_next,1); 0; 0];
        Ay = [P(i,2); 0; 0; P(i_next,2); 0; 0];
        Acoefs(:, i) = Tmat \ Ax;
        Bcoefs(:, i) = Tmat \ Ay;
    end

    %% === TIEMPO EN EL CICLO DE TRAYECTORIA ===
    t_total = 3 * tf_segmento;
    t_mod = mod(t, t_total);

    % -- Determinar segmento actual y tiempo local --
    if t_mod <= tf_segmento
        seg = 1; tau = t_mod;
    elseif t_mod <= 2*tf_segmento
        seg = 2; tau = t_mod - tf_segmento;
    else
        seg = 3; tau = t_mod - 2*tf_segmento;
    end

    %% === EVALUACIÓN DE POLINOMIOS PARA Xd Y Xdp ===
    A = Acoefs(:, seg);
    B = Bcoefs(:, seg);

    xd  = polyval(flip(A'), tau);
    yd  = polyval(flip(B'), tau);
    xdp = polyval(polyder(flip(A')), tau);
    ydp = polyval(polyder(flip(B')), tau);

    Xd  = [xd; yd];
    Xdp = [xdp; ydp];

    %% === CINEMÁTICA INVERSA Y DIFERENCIAL ===
    qd = CINE_INV(Xd);
    if any(~isfinite(qd)) || ~isreal(qd)
        sal = zeros(8,1);
        return;
    end

    J = Ja(qd);
    if size(J,1) ~= 2 || size(J,2) ~= 2 || abs(det(J)) < 1e-9
        sal = zeros(8,1);
        return;
    end

    qdp = inv(J) * Xdp;
    if any(~isfinite(qdp)) || ~isreal(qdp)
        sal = zeros(8,1);
        return;
    end

    %% === CÁLCULO DE ERRORES ===
    e  = q  - qd;    % Error de posición
    ep = qp - qdp;   % Error de velocidad

    %% === LEY DE CONTROL PID ===
    tau = -KpPID*e - KdPID*ep - KiPID*Ie;  % Control PID con término integral

    %% === SATURACIÓN DE TORQUES POR ARTICULACIÓN ===
    tau(1) = max(min(tau(1),  15), -15);
    tau(2) = max(min(tau(2),  10), -10);

    %% === SALIDA FINAL ===
    % [torques; posición deseada (cartesiano); posición deseada (articular); error]
    sal = [tau; Xd; qd; e];
end
