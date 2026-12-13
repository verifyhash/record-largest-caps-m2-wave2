// Standalone Magma verification for:
//   (1) Complete 2791-cap in PG(10, 3) -> [2791, 2780, 4]_3 linear code
//   (2) Complete 390-cap in PG(4, 13)  -> [390, 385, 4]_13 linear code
// Usage: magma verify_magma.m

function HexVal(ch)
    if ch ge "0" and ch le "9" then return StringToInteger(ch); end if;
    return 10 + StringToCode(ch) - StringToCode("A");
end function;

function LoadMatrix(fname, q, nrows)
    F := GF(q);
    lines := Split(Read(fname), "\n");
    mat_rows := [];
    for L in lines do
        s := &cat Split(L, " \t\r");
        if #s eq 0 or s[1] eq "#" then continue; end if;
        Append(~mat_rows, [ F!HexVal(s[j]) : j in [1..#s] ]);
        if #mat_rows eq nrows then break; end if;
    end for;
    assert #mat_rows eq nrows;
    return Matrix(F, nrows, #mat_rows[1], mat_rows);
end function;

// 1. PG(10, 3) 2791-cap
H1 := LoadMatrix("caps/pg10_3_2791.txt", 3, 11);
assert Ncols(H1) eq 2791 and Rank(H1) eq 11;
C1_dual := LinearCode(H1);
C1 := Dual(C1_dual);
d1 := MinimumDistance(C1);
assert d1 eq 4;
wd1 := WeightDistribution(C1_dual);
assert wd1[2][1] eq 1729 and wd1[#wd1][1] eq 2257 and wd1[#wd1][2] eq 10;
printf "[MAGMA PASS] PG(10, 3) 2791-cap: [2791, 2780, %o]_3, w_min=%o, w_max=%o (s_min=%o).\n",
    d1, wd1[2][1], wd1[#wd1][1], 2791 - wd1[#wd1][1];

// 2. PG(4, 13) 390-cap
H2 := LoadMatrix("caps/pg4_13_390.txt", 13, 5);
assert Ncols(H2) eq 390 and Rank(H2) eq 5;
C2_dual := LinearCode(H2);
C2 := Dual(C2_dual);
d2 := MinimumDistance(C2);
assert d2 eq 4;
wd2 := WeightDistribution(C2_dual);
assert wd2[2][1] eq 250 and wd2[#wd2][1] eq 388 and wd2[#wd2][2] eq 48;
printf "[MAGMA PASS] PG(4, 13) 390-cap: [390, 385, %o]_13, w_min=%o, w_max=%o (s_min=%o).\n",
    d2, wd2[2][1], wd2[#wd2][1], 390 - wd2[#wd2][1];

quit;
