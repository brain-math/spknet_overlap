% function that search for the mean input <I_input> that generates the target firing
% rate <r_target> given the parameters <params_th>

function I_target = Search_Input(I_input, params_th, r_target)

% Make sure the firing rate targe stays in the range of [r_lb, r_ub]
I_ub = 50;
I_lb = -50;

% [r_ub,~] =  Jun21_2019_EIF_steady(I_input + I_ub,params_th);
% [r_lb,~] =  Jun21_2019_EIF_steady(I_input + I_lb,params_th);

% Bisection method to try to find I_target
while (I_ub - I_lb) > 1e-7

I_mid = (I_ub + I_lb) / 2;
r_mid = Jun21_2019_EIF_steady(I_mid + I_input, params_th);

if r_mid < r_target
    I_lb = I_mid;
else
    I_ub = I_mid;
end

end

I_target = I_mid;

end

