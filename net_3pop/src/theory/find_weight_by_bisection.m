function weight_target = find_weight_by_bisection(target_value, weight_bounds, eval_func, tolerance, max_iterations)
% Generic bisection method to find a weight that produces a target value
%
% Args:
%   target_value (scalar): The target value we want to achieve
%   weight_bounds (2-element vector): [lower_bound, upper_bound] for the weight
%   eval_func (function handle): Function that takes a weight and returns the resulting value
%   tolerance (scalar, optional): Convergence tolerance (default: 1e-6)
%   max_iterations (scalar, optional): Maximum number of iterations (default: 50)
%
% Returns:
%   weight_target (scalar): The weight that produces the target value

if nargin < 4, tolerance = 1e-6; end
if nargin < 5, max_iterations = 50; end

weight_left = weight_bounds(1);
weight_right = weight_bounds(2);

for k = 1:max_iterations
    weight_mid = (weight_left + weight_right) / 2;
    current_value = eval_func(weight_mid);
    
    % Check convergence
    if abs(current_value - target_value) < tolerance
        break;
    end
    
    if current_value < target_value
        % Current value is too low, need to increase weight (make it less negative for inhibition)
        weight_left = weight_mid;
    else
        % Current value is too high, need to decrease weight (make it more negative for inhibition)
        weight_right = weight_mid;
    end
end

weight_target = (weight_left + weight_right) / 2;
end