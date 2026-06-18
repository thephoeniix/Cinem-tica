function x=dJa(q,dq)
% DERIVADA DEL JACOBIANO ANALITICO PARA EL ROBOT MANIPULADOR DE 2 GRADOS DE LIBERTAD

% la funcion recibe como entrada 
% q => estados del sistema           q1,  q2
% dq => deriavada de los estados    dq1, dq2
% p => parametros                  masa, longitud de los eslabones, inercia, fricción, etc.
% como salida entrega una matriz de 2x2

% con el objetivo de acelerar el procesamiento se hacen las siguientes sustitucione 
 s1 = sin(q(1));         c1 = cos(q(1));
 s2 = sin(q(2));         c2 = cos(q(2));
s12 = sin(q(1)+q(2));   c12 = cos(q(2)+q(2));

q1 = q(1);
q2 = q(2);

dq1 = dq(1);
dq2 = dq(2);

% Parametros del sistema
p  = P(1);

% longitud eslabones
l1 = p(5);
l2 = p(6);

dJ11 =  (-l2*c12-l1*c1)*dq1-l2*c12*dq2;
dJ12 = -l2*c12*(dq1+dq2);
dJ21 =  (-l2*s12-l1*s1)*dq1-l2*s12*dq2;
dJ22 = -l2*s12*(dq1+dq2);


x = [dJ11 dJ12;
     dJ21 dJ22];
