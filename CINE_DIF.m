% Cinematica diferencial para el robot planar
% la funcion recibe como entrada 
% q  => estados del sistema         q1, q2
% dq => estados del sistema         dq1, dq2
% Como salida entrega un vector de 2x1

function y = cine_dif(w)

q  = [w(1); w(2)];
dq = [w(3); w(4)];

J = Ja(q);

%Velocidad lineal del efector final
Xmp = J*dq;

y = [Xmp];