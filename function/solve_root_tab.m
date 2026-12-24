function res = solve_root_tab(exprStr, intervalStr, tol, method, maxIter)
    if nargin < 5, maxIter = 1000; end
    [a, b] = parse_interval(intervalStr);
    if ~(tol > 0) || ~isfinite(tol)
        error("Sai số cho phép phải là số dương.");
    end
    exprStr = strtrim(string(exprStr));
    if strlength(exprStr) == 0
        error("Phương trình không được để trống.");
    end
    try
        fSym = str2sym(exprStr);
        f = matlabFunction(fSym, 'Vars', 'x');
        df = matlabFunction(diff(fSym, 'x'), 'Vars', 'x');
    catch
        error("Cú pháp phương trình không hợp lệ. Ví dụ đúng: x^3 - x - 1 hoặc exp(x) - 3*x.");
    end
    switch strtrim(string(method))
        case "Chia đôi"
            [root, iter] = bisection_method(f, a, b, tol, maxIter);
        case {"Newton(tiếp tuyến)", "Newton (tiếp tuyến)"}
            x0 = (a + b) / 2;
            [root, iter] = newton_method(f, df, x0, tol, maxIter);
        case "Lặp"
            x0 = (a + b) / 2;
            df0 = df(x0);
            if abs(df0) < 1e-12
                error("Đạo hàm tại điểm khởi tạo quá nhỏ, không thể tạo hàm lặp.");
            end
            lambda = 1 / df0;
            g = @(x) x - lambda * f(x);
            [root, iter] = fixed_point_method(g, f, x0, tol, maxIter);
        otherwise
            error("Phương pháp không hợp lệ.");
    end
    res = struct("root", root, "iter", iter, "a", a, "b", b, "f", f);
end

function [a, b] = parse_interval(rawStr)
    s = strtrim(string(rawStr));
    if strlength(s) == 0
        error("Khoảng phân ly nghiệm không được để trống.");
    end
    s = erase(s, ["[", "]", "(", ")"]);
    s = replace(s, [";", ","], " ");
    vals = str2double(split(strtrim(s)));
    vals = vals(~isnan(vals));
    if numel(vals) ~= 2 || ~all(isfinite(vals))
        error("Khoảng phân ly không hợp lệ. Ví dụ đúng: 1, 2 hoặc [1; 2].");
    end
    a = vals(1);
    b = vals(2);
    if a >= b
        error("Cần nhập a < b (bạn đang nhập a = %g, b = %g).", a, b);
    end
end

function [c, iter] = bisection_method(f, a, b, tol, maxIter)
    fa = f(a); fb = f(b);
    if abs(fa) == 0, c = a; iter = 0; return; end
    if abs(fb) == 0, c = b; iter = 0; return; end
    if fa * fb > 0
        error("f(a) và f(b) phải trái dấu nhau (f(a)*f(b) < 0) để dùng phương pháp Chia đôi.");
    end
    for iter = 1:maxIter
        c = (a + b) / 2;
        fc = f(c);
        if abs(fc) < tol || (b - a) / 2 < tol
            return;
        end
        if fa * fc < 0
            b = c; fb = fc;
        else
            a = c; fa = fc;
        end
    end
    error("Phương pháp Chia đôi không hội tụ sau %d lần lặp.", maxIter);
end

function [x1, iter] = newton_method(f, df, x0, tol, maxIter)
    x = x0;
    for iter = 1:maxIter
        dfx = df(x);
        if abs(dfx) < 1e-12
            error("Đạo hàm f'(x) = 0 tại x = %g, Newton thất bại.", x);
        end
        x1 = x - f(x) / dfx;
        if ~isfinite(x1)
            error("Phương pháp Newton phân kỳ.");
        end
        if abs(x1 - x) < tol || abs(f(x1)) < tol
            return;
        end
        x = x1;
    end
    error("Phương pháp Newton không hội tụ sau %d lần lặp.", maxIter);
end

function [x1, iter] = fixed_point_method(g, f, x0, tol, maxIter)
    x = x0;
    for iter = 1:maxIter
        x1 = g(x);
        if ~isfinite(x1) || abs(x1) > 1e8
            error("Phương pháp Lặp phân kỳ. Thử thu hẹp khoảng phân ly nghiệm.");
        end
        if abs(x1 - x) < tol || abs(f(x1)) < tol
            return;
        end
        x = x1;
    end
    error("Phương pháp Lặp không hội tụ sau %d lần lặp.", maxIter);
end