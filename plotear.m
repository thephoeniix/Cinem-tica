clc;
close all;

opcion = 1;

if opcion == 1
    save t t
    save Xd Xd
    save X X
    save qd qd
    save q q
    save qp qp
    save tau tau
end

if opcion == 2
    load t t
    load Xd Xd
    load X X
    load qd qd
    load q q
    load qp qp
    load tau tau
end

figure (1)
subplot(2,1,1);plot(t,q(:,1),'r',t,qd(:,1),'b');grid;title('q1 vs qd1');legend('q1','qd1');
subplot(2,1,2);plot(t,q(:,2),'r',t,qd(:,2),'b');grid;title('q2 vs qd2');legend('q2','qd2');

figure (2)
subplot(2,1,1);plot(t,X(:,1),'r',t,Xd(:,1),'b');grid;title('x vs xd');legend('x','xd');
subplot(2,1,2);plot(t,X(:,2),'r',t,Xd(:,2),'b');grid;title('y vs yd');legend('y','yd');

figure (3)
plot(X(:,1),X(:,2),'b',Xd(:,1),Xd(:,2),'--r');grid;title('Trayectoria (real vs deseada)');

figure(4)
subplot(2,1,1);plot(t,tau(:,1),'r');grid;title('Par 1');
subplot(2,1,2);plot(t,tau(:,2),'b');grid;title('Par 2');


