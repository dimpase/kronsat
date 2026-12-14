# Quick check of the complete exposed face using ordinary GAP character tables.
# Run in a fresh GAP session: gap -q -A face72.g
CheckFace72 := function()
    local schur, lambda, beta, mu, A, W, x, y, cells, weights, z, bound,
          P, I, i, j, t, expected, vertices, middle, H;

    # Frobenius formula for a small Schur polynomial.
    schur := function(shape, variables)
        local k, tbl, rows, chi, types, cent;
        k := Sum(shape);
        if k = 0 then return 1; fi;
        tbl := CharacterTable(SymmetricGroup(k));
        rows := Irr(tbl);
        chi := rows[Position(CharacterParameters(tbl), [1,shape])];
        types := List(ClassParameters(tbl), p -> p[2]);
        cent := SizesCentralizers(tbl);
        return Sum([1..Length(chi)], i -> (chi[i]/cent[i])
                   * Product(types[i], j -> Sum(variables, v -> v^j)));
    end;

    lambda := [17,15,13,11,9,7];
    beta := [19,15,13,11,9,5];  # conjugate of mu
    A := [5,4,3,2,1,0];  W := [-2,-4,-8,-10];
    x := List([1..6], i -> Indeterminate(Rationals, Concatenation("x",String(i))));
    y := List([1..4], i -> Indeterminate(Rationals, Concatenation("y",String(i))));
    cells := Cartesian([1..6], [1..4]);
    SortBy(cells, p -> -A[p[1]]-W[p[2]]);
    weights := List(cells, p -> A[p[1]]+W[p[2]]);
    z := List(cells, p -> x[p[1]]*y[p[2]]);
    mu := List([1..24], i -> Number(beta, t -> t>=i));

    # In both alternants for s_mu(XY), a leading permutation can only
    # permute tied weights. The quotient factors into smaller Schur polynomials.
    P := 1;
    for t in Set(weights) do
        I := Positions(weights,t);
        P := P * schur(Filtered(mu{I}, r -> r>0), z{I});
    od;

    # Extract [x^lambda] P via normalized derivatives at x=0.
    # Every nonconstant term of Delta(X) lowers weight, so this gives
    # exactly the part at the upper bound of (s_lambda * s_mu)(Y).
    bound := weights*mu - A*lambda;
    H := P;
    for i in [1..6] do
        for j in [1..lambda[i]] do H := Derivative(H,x[i]); od;
        H := Value(H,[x[i]],[0])/Factorial(lambda[i]);
    od;
    vertices := [[32,29,7,4],[34,25,11,2],[34,26,8,4],[32,28,10,2]];
    middle := [33,27,9,3];
    expected := Sum(vertices, v -> Product([1..4], k -> y[k]^v[k]));
    if bound<>-276 or H<>expected or vertices[1]+vertices[2]<>2*middle
       or middle in vertices or W*middle<>bound then
        Error("Unexpected initial form or midpoint");
    fi;
    Print("Maximum weight = ",bound,"\nInitial form = ",H,"\n",
          "Four vertex coefficients = 1. Midpoint coefficient = 0.\n");
    return H;
end;;
CheckFace72();;
