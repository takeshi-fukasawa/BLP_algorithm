function [resid,Jac]=func_for_Newton(delta,weight,mu_ijt,...
    S_jt_data)

    global s_jt_predict s_ijt

    %%% resid=log(S_jt_data)-log(s_jt_predict);
    
    %%% T==1 only !! %%%%
      [J,ns,~,T]=size(mu_ijt);
      u_ijt=delta+mu_ijt;%J*I*1*T

    numer=exp(u_ijt);%J*ns*1*T
    denom=sum(numer,1)+1;%1*ns*1*T
    s_ijt=numer./denom;%J*ns*1*T

    s_jt_predict=sum(s_ijt.*weight,2);%J*1*1*T
    resid=log(S_jt_data)-log(s_jt_predict);%J*1*1*T


    if nargout>=2
        %Jac=...
        %    -eye(J)+...
        %    (sum(reshape(weight,1,1,ns).*reshape(s_ijt,J,1,ns).*...
        %    reshape(s_ijt,1,J,ns),3))./reshape(s_jt_predict,J,1,1,1);%J*J
        
        weighted_s_ijt=reshape(weight,1,ns).*s_ijt;%J*ns
        Jac=-eye(J)+...
                reshape(s_ijt,J,ns)*reshape(weighted_s_ijt',ns,J)./reshape(s_jt_predict,J,1,1,1);
    end
    
end
