function x=Sistema(w)
% ESTA FUNCION MODELA AL ROBOT MANIPULADOR DE 2 GRADOS DE LIBERTAD (vertical)     


q   = [w(1); w(2)];
dq  = [w(3); w(4)];
tau = [w(5); w(6)];

% dinamica del sistema
ddq = inv(H(q))*(tau-C(q,dq)*dq-B*dq-G(q));

x = [ddq];
