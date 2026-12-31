global s_jt_predict s_ijt

%% Try Iaria & Wang (2025)'s hybrid algorithm
%%% Fixed-point iteration => Newton

TOL=1e-12;
alpha0=0.130707;
ITER_MAX=1000;

%%% hybrid_spec==1: Use Iaria & Wang 2025's threshold (cf. Section 6 of their paper)



    iter_BLP_contraction=0;
    iter_Newton=0;

    delta=delta_initial0;

    contraction_step=1;
    tic
    for iter=1:ITER_MAX
        [resid]=func_for_Newton(delta,weight,mu_ijt_est,...
                S_jt_data);

        DIST=max(abs(resid));
        if DIST<TOL
            break;
        else
            s_0t_predict=1-sum(s_jt_predict(:));
            threshold=alpha0.*s_0t_predict.*min(s_jt_predict(:))./...
                    (2.64*J)...
                    .*s_0t_predict;
            threshold=threshold.^(1/3);
            %threshold=max(threshold,1e-1);%%%%


            if DIST>threshold
                iter_BLP_contraction=iter_BLP_contraction+1;
                delta=delta+resid;
            else
                iter_Newton=iter_Newton+1;

                weighted_s_ijt=reshape(weight,1,ns).*s_ijt;%J*ns
                Jac=-eye(J)+...
                    reshape(s_ijt,J,ns)*reshape(weighted_s_ijt',ns,J)./reshape(s_jt_predict,J,1,1,1);
                delta=delta-Jac\resid;
            end
        end

    end
    t_hybrid=toc;

    if DIST<TOL
        conv=1;
    else
        conv=0;
    end

    [s_jt_predict_hybrid,~]=...
        share_func(delta+mu_ijt_est,zeros(1,ns,1,T),rho_est,weight);%J*1*G*T

    DIST=max(abs(log(S_jt_data)-log(s_jt_predict_hybrid)));

    small_DIST=(DIST<TOL);

        result_hybrid_1(m,:)=[iter_BLP_contraction,iter_Newton,t_hybrid,...
            conv,log10(DIST),small_DIST];

