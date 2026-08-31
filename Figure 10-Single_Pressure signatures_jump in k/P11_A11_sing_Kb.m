%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   A pressure signature code for the standard non-dimensional blood flow model Riemann problem using general tube law.
%
%   Bethel fecit, AD 2025.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc
close all

format short

% Set initial conditions for the Riemann problem
u1 = 0.2;
A1 = 0.8;

u2 = 0.8;

A2bar= 1;
k2=1.1;
m=10;
n=1.5;

%initial guess for the resonant solutions
A11_guess = 1.05;
A12_guess = A11_guess;
guess_Ro0oS = [0.10905    0.0759    0.1674    0.1722];
guess_Ro0oR = [0.2587    0.3765    0.4959    0.5630];
guess_RoSS = [0.0508    0.1486];
guess_RoSR = [0.2741    0.4020];


 dur=0.005;
A2range= 0.06:dur:2;

% tube laws/pressures_Pebar=0
          
            P1=@(A) (A.^m-A.^(-n)); 

% Define the loop for A2
for An = 1:length(A2range)
        A2 = A2range(An);
        disp('A2:');
        disp(A2);

       c2=sqrt(k2*(m*(A2/A2bar).^m+n*(A2/A2bar).^(-n)));

if u2<c2 && u2>-c2  % Consider only subcritical regime

 % solve the equations and decide what type of solution
    [exitflag_RoSS,guess_RoSS] = resonance_RoSS_sing_gen(u1,u2,k2,m,n,A2bar,A1,A2,guess_RoSS,A12_guess);
    [exitflag_RoSR,guess_RoSR] = resonance_RoSR_sing_gen(u1,u2,k2,m,n,A2bar,A1,A2,guess_RoSR,A12_guess);
    [exitflag_Ro0oS,guess_Ro0oS] = resonance_Ro0oS_sing_gen(u1,u2,k2,m,n,A2bar,A1,A2,guess_Ro0oS,A11_guess);
    [exitflag_Ro0oR,guess_Ro0oR] = resonance_Ro0oR_sing_gen(u1,u2,k2,m,n,A2bar,A1,A2,guess_Ro0oR,A11_guess);

    [x, exitflag] = classical_sing_gen(u1,u2,k2,m,A2bar,A1,A2,n);
 
 
% Plot Pressure, P
  
    figure(1)
    box on
  if u2<c2 && u2>-c2  % Consider only subcritical regime

        if exitflag_Ro0oS == 1 && guess_Ro0oS(1)>0 && guess_Ro0oS(2)>0 && guess_Ro0oS(3)>0 && guess_Ro0oS(4)>0
            hold on
            p11=P1(guess_Ro0oS(5));
            plot(guess_Ro0oS(5),p11, '.',"MarkerEdgeColor", "#7e1e9c", "MarkerFaceColor","#7e1e9c"); % Plots purple dots on parameter space graph

        elseif exitflag_Ro0oR == 1 && guess_Ro0oR(1)>0 && guess_Ro0oR(2)>0 && guess_Ro0oR(3)>0 && guess_Ro0oR(4)>0
            hold on
            p11=P1(guess_Ro0oR(5));
            plot(guess_Ro0oR(5),p11, 'y.'); % Plots yellow dots on parameter space graph

        elseif exitflag_RoSS == 1 && guess_RoSS(1)>0 && guess_RoSS(2)>0 
            hold on
            p11=P1(guess_RoSS(3));
            plot(guess_RoSS(3),p11, 'o',"MarkerEdgeColor", [0.8500 0.3250 0.0980], "MarkerFaceColor",[0.8500 0.3250 0.0980]); % Plots orange dots on parameter space graph
        
        elseif exitflag_RoSR == 1 && guess_RoSR(1)>0 && guess_RoSR(2)>0 
            hold on
            p11=P1(guess_RoSR(3));
            plot(guess_RoSR(3),p11, 'm.'); % Plot magenta dots on bifurcation graph

       elseif exitflag==1 && x(3)>0 && x(1)>0 
                
            if x(1) <= A1 && x(3) <= A2  % RoR 
                hold on
                p11=P1(x(1));
                plot(x(1),p11, 'b.');    % Plots blue dots on parameter space graph
        
            elseif x(1) <= A1 && x(3) > A2 % RoS
                hold on
                p11=P1(x(1));
                plot(x(1),p11, 'g.');    % Plots green dots on parameter space graph
        
            elseif x(1) > A1 && x(3) <= A2  % SoR
                hold on
                p11=P1(x(1));
                plot(x(1),p11, 'c.');   % Plots cyan dots on parameter space graph
        
            elseif x(1) > A1 && x(3) > A2 % SoS
                hold on
                p11=P1(x(1));
                plot(x(1),p11, 'r.');   % Plots red dots on parameter space graph
            end
        else                    % No solution
            hold on  
            plot(A2,P1(A2), 'k.');   % Plots black cross on parameter space graph
       end
 end
    xlabel('$A_{11}$','interpreter','latex','FontSize',11)
    ylabel('$\Delta p_{11}$','interpreter','latex','FontSize',11)
   
end 
 xlim([0 max(x)])  
end %A2
