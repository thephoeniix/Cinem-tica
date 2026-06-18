function [ref, t] = buildReferences(verts, dt)
    % Crea referencias suaves usando interpolación polinomial por tramos
    n = size(verts,1)-1;
    T = 5;  % duración por segmento
    t = 0:dt:n*T;

    xd = []; yd = []; xdot = []; ydot = []; phid = []; phidot = [];

    for i = 1:n
        p0 = verts(i,:);
        p1 = verts(i+1,:);

        tau = 0:dt:T;
        s = 10*(tau/T).^3 - 15*(tau/T).^4 + 6*(tau/T).^5; % perfil suave
        ds = (30*(tau.^2)/T^3 - 60*(tau.^3)/T^4 + 30*(tau.^4)/T^5);

        xseg = (1-s)*p0(1) + s*p1(1);
        yseg = (1-s)*p0(2) + s*p1(2);
        dxseg = ds*(p1(1)-p0(1));
        dyseg = ds*(p1(2)-p0(2));

        phi = atan2(p1(2)-p0(2), p1(1)-p0(1)) * ones(size(tau));
        dphi = zeros(size(tau));

        xd = [xd, xseg];
        yd = [yd, yseg];
        xdot = [xdot, dxseg];
        ydot = [ydot, dyseg];
        phid = [phid, phi];
        phidot = [phidot, dphi];
    end

    ref.xd = xd;
    ref.yd = yd;
    ref.xdot = xdot;
    ref.ydot = ydot;
    ref.phid = phid;
    ref.phidot = phidot;
end
