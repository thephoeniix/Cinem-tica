% ==========================================================
%% === Actividad 01 - Dinámica y control de manipuladores ===
% =========== Karina Fernanda Maldonado Murillo ============
% ============= Brisa Itzel Reyes Castro ===================
% ============= Josué Aldemar Garduño Gómez ================
% ==========================================================|


clc; close all;

%% Verificar variables necesarias
required_vars = {'t','q','qd','qp','tau','X','Xd'};
for i = 1:length(required_vars)
    if ~exist(required_vars{i}, 'var')
        error(['Variable "', required_vars{i}, '" no encontrada. Corre primero la simulación.']);
    end
end

%% Asegurar mismas longitudes
min_len = min([length(t), size(q,1), size(qd,1), size(qp,1), size(tau,1), size(X,1), size(Xd,1)]);
t = t(1:min_len);
q = q(1:min_len, :);
qd = qd(1:min_len, :);
qp = qp(1:min_len, :);
tau = tau(1:min_len, :);
X = X(1:min_len, :);
Xd = Xd(1:min_len, :);

%% Velocidad deseada aproximada
Xdp = [diff(Xd(:,1)) / mean(diff(t)); 0];
Ydp = [diff(Xd(:,2)) / mean(diff(t)); 0];
Xdp = [Xdp, Ydp];

%% Velocidad cartesiana real (dX = J*qp)
dX = zeros(min_len, 2);
for i = 1:min_len
    dX(i,:) = Ja(q(i,:)') * qp(i,:)';
end

%% 1. Trayectoria XY
figure;
plot(Xd(:,1), Xd(:,2), '--', 'Color', [0.1 0.6 0.8], 'DisplayName','Ruta deseada'); hold on;
plot(X(:,1), X(:,2), '-', 'Color', [0.9 0.4 0.2], 'LineWidth', 1.5, 'DisplayName','Ruta seguida');
xlabel('x [m]'); ylabel('y [m]'); grid on; legend();
title('Comparación de trayectoria deseada y real');

%% 2. Posiciones articulares y errores
e = q - qd;
figure;
subplot(2,2,1); plot(t, qd(:,1), '--', 'Color', [0.4 0.2 0.8], 'DisplayName','q1 ref.'); hold on;
plot(t, q(:,1), '-', 'Color', [0.2 0.7 0.3], 'DisplayName','q1 med.'); grid on; legend();
title('Articulación 1 - Posición'); xlabel('Tiempo [s]'); ylabel('[rad]');

subplot(2,2,2); plot(t, e(:,1), '-', 'Color', [0.7 0 0.1]);
title('Articulación 1 - Error'); xlabel('Tiempo [s]'); ylabel('[rad]'); grid on;

subplot(2,2,3); plot(t, qd(:,2), '--', 'Color', [0.4 0.2 0.8], 'DisplayName','q2 ref.'); hold on;
plot(t, q(:,2), '-', 'Color', [0.2 0.7 0.3], 'DisplayName','q2 med.'); grid on; legend();
title('Articulación 2 - Posición'); xlabel('Tiempo [s]'); ylabel('[rad]');

subplot(2,2,4); plot(t, e(:,2), '-', 'Color', [0.7 0 0.1]);
title('Articulación 2 - Error'); xlabel('Tiempo [s]'); ylabel('[rad]'); grid on;

%% 3. Posición cartesiana y error
ec = X - Xd;
figure;
subplot(2,2,1); plot(t, Xd(:,1), '--', 'Color', [0 0.6 0.8]); hold on;
plot(t, X(:,1), '-', 'Color', [0.8 0.3 0.1]); grid on; legend('x ref.','x real');
title('Eje X - Posición'); xlabel('Tiempo [s]'); ylabel('[m]');

subplot(2,2,2); plot(t, ec(:,1), '-', 'Color', [0.5 0 0.5]);
title('Eje X - Error'); xlabel('Tiempo [s]'); ylabel('[m]'); grid on;

subplot(2,2,3); plot(t, Xd(:,2), '--', 'Color', [0 0.6 0.8]); hold on;
plot(t, X(:,2), '-', 'Color', [0.8 0.3 0.1]); grid on; legend('y ref.','y real');
title('Eje Y - Posición'); xlabel('Tiempo [s]'); ylabel('[m]');

subplot(2,2,4); plot(t, ec(:,2), '-', 'Color', [0.5 0 0.5]);
title('Eje Y - Error'); xlabel('Tiempo [s]'); ylabel('[m]'); grid on;

%% 4. Velocidad cartesiana y errores
ev = dX - Xdp;
figure;
subplot(2,2,1); plot(t, Xdp(:,1), '--', 'Color', [0.1 0.3 0.9]); hold on;
plot(t, dX(:,1), '-', 'Color', [0.9 0.6 0]); grid on;
legend('vx ref.','vx real');
title('Velocidad X'); xlabel('Tiempo [s]'); ylabel('[m/s]');

subplot(2,2,2); plot(t, ev(:,1), '-', 'Color', [0.3 0 0.3]);
title('Error Velocidad X'); xlabel('Tiempo [s]'); ylabel('[m/s]'); grid on;

subplot(2,2,3); plot(t, Xdp(:,2), '--', 'Color', [0.1 0.3 0.9]); hold on;
plot(t, dX(:,2), '-', 'Color', [0.9 0.6 0]); grid on;
legend('vy ref.','vy real');
title('Velocidad Y'); xlabel('Tiempo [s]'); ylabel('[m/s]');

subplot(2,2,4); plot(t, ev(:,2), '-', 'Color', [0.3 0 0.3]);
title('Error Velocidad Y'); xlabel('Tiempo [s]'); ylabel('[m/s]'); grid on;

%% 5. Torques de control
figure;
subplot(2,1,1); plot(t, tau(:,1), '-', 'Color', [0.9 0.1 0.1]); legend('Torque 1');
title('Torque - Articulación 1'); xlabel('Tiempo [s]'); ylabel('[Nm]'); grid on;

subplot(2,1,2); plot(t, tau(:,2), '-', 'Color', [0.2 0.4 0.9]); legend('Torque 2');
title('Torque - Articulación 2'); xlabel('Tiempo [s]'); ylabel('[Nm]'); grid on;

%% 6. Potencia instantánea
P = sum(tau .* qp, 2);
figure;
plot(t, P, '-', 'Color', [0.6 0 0.6]); legend('Potencia Instantánea');
title('Potencia Total Instantánea'); xlabel('Tiempo [s]'); ylabel('[W]'); grid on;

%% 7. ECM cartesiano
ECM_x = mean(ec(:,1).^2);
ECM_y = mean(ec(:,2).^2);
ECM_total = sqrt(ECM_x^2 + ECM_y^2);
figure;
bar([ECM_x, ECM_y, ECM_total], 'FaceColor', [0.2 0.6 0.8]);
set(gca, 'XTickLabel', {'ECM_x','ECM_y','ECM_{total}'});
title('Error Cuadrático Medio (ECM)'); ylabel('[m]');

%% 8. RMS de la potencia
P_rms = sqrt(mean(P.^2));
figure;
bar(P_rms, 'FaceColor', [0.8 0.4 0.1]);
title('Potencia Total - RMS'); ylabel('[W]');
set(gca, 'XTickLabel', {'Potencia RMS'});

%% 9. Mostrar resultados numéricos en consola
disp('==============================================');
disp('Resultados Numéricos del Análisis de Control');
disp('==============================================');
fprintf('ECM en x:       %.6f m\n', ECM_x);
fprintf('ECM en y:       %.6f m\n', ECM_y);
fprintf('ECM total:      %.6f m\n', ECM_total);
fprintf('Potencia RMS:   %.6f W\n', P_rms);
disp('==============================================');
