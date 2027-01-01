function q = quest_algorithm_newton_analytic(Di, Ds)

    n = size(Di, 2);
    B = zeros(3, 3);
    for k = 1:n
        B = B + (1/n) * Ds(:, k) * Di(:, k)';
    end

    sigma = trace(B);
    S = B + B';

    z = [B(3,2) - B(2,3);
         B(1,3) - B(3,1);
         B(2,1) - B(1,2)];

    tr_adjS = 0.5 * (trace(S)^2 - trace(S*S));

    a = sigma^2 - tr_adjS;
    b = sigma^2 + z.' * z;
    c = det(S) + z.' * S * z;
    d = z.' * (S*S) * z;

    lambda = 1.0;
    tol = 1e-12;
    max_iter = 20;

    for iter = 1:max_iter
        f  = lambda^4 - (a+b)*lambda^2 - c*lambda + (a*b + c*sigma - d);
        df = 4*lambda^3 - 2*(a+b)*lambda - c;

        lambda_new = lambda - f / df;

        if abs(lambda_new - lambda) < tol
            lambda = lambda_new;
            break;
        end
        lambda = lambda_new;
    end

    trB = sigma;
    M = [trB,              B(3,2)-B(2,3),  B(1,3)-B(3,1),  B(2,1)-B(1,2);
         B(3,2)-B(2,3),  -trB+2*B(1,1),   B(1,2)+B(2,1),  B(1,3)+B(3,1);
         B(1,3)-B(3,1),   B(1,2)+B(2,1), -trB+2*B(2,2),   B(2,3)+B(3,2);
         B(2,1)-B(1,2),   B(1,3)+B(3,1),  B(2,3)+B(3,2), -trB+2*B(3,3)];

    Aq = (lambda + sigma) * eye(3) - S;

    qv = Aq \ z;

    q = [1; qv];
    q = q / norm(q);

    if q(1) < 0
        q = -q;
    end

end
