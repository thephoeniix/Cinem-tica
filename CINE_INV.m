%Cinematica inversa
%Entran coordenadas operacionales deseadas para ser mapeadas al espacio articular
%Como salida se tienen las coordenadas articulares deseadas

function q = CINE_INV(x)
    global l1 l2
    Config = 1; % +1 codo abajo, -1 codo arriba

    px = x(1); 
    py = x(2);

    % Validar que el punto esté dentro del alcance
    D = (px^2 + py^2 - l1^2 - l2^2) / (2 * l1 * l2);
    if abs(D) > 1
        warning('Punto fuera del alcance del robot.');
        q = [0; 0];  % o valores previos
        return;
    end


    D1 = sqrt(1 - D^2);
    qd2 = atan2(Config * D1, D);

    D2 = l2 * sin(qd2);
    D3 = l1 + l2 * cos(qd2);
    qd1 = atan2(py, px) - atan2(D2, D3);

    q = [qd1; qd2];
end
