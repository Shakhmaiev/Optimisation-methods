#include <iostream>
#include <vector>
#include <iomanip>
#include <cmath>
#include <string>
#include <limits>
#include <algorithm>
#include <numeric>

using namespace std;

const double EPS = 1e-9;

struct Point
{
    double x1, x2;
};

struct Constraint
{
    double a1, a2, b;
};

struct SimplexResult
{
    double x1 = 0;
    double x2 = 0;
    double z = 0;
    vector<double> shadow;
    vector<Point> path;
    bool ok = true;
    bool unbounded = false;
};

struct TwoPhaseResult
{
    double x1 = 0;
    double x2 = 0;
    double W = 0;
    bool ok = true;
};

struct RosenResult
{
    double x1 = 0;
    double x2 = 0;
    double z = 0;
    vector<double> u;
    vector<Point> path;
};

// Формат числа як звичайного дробу
string frac(double x)
{
    if (fabs(x) < 1e-9)
        return "0";

    for (int d = 1; d <= 1000; d++)
    {
        long long n = llround(x * d);

        if (fabs(x - (double)n / d) < 1e-7)
        {
            long long g =
                gcd(llabs(n), (long long)d);

            n /= g;
            long long den = d / g;

            if (den == 1)
                return to_string(n);

            return to_string(n) + "/" +
                   to_string(den);
        }
    }

    ostringstream out;
    out << fixed << setprecision(6) << x;
    return out.str();
}

// Симплексний поворот
void pivot(vector<vector<double>>& T,
           vector<int>& basis,
           int row,
           int col)
{
    int R = T.size();
    int C = T[0].size();

    double p = T[row][col];

    for (int j = 0; j < C; j++)
        T[row][j] /= p;

    for (int i = 0; i < R; i++)
    {
        if (i == row)
            continue;

        double k = T[i][col];

        if (fabs(k) < EPS)
            continue;

        for (int j = 0; j < C; j++)
            T[i][j] -= k * T[row][j];
    }

    basis[row] = col;
}

// Вибір ведучого стовпця
int chooseColumn(const vector<vector<double>>& T,
                 string rule)
{
    int m = T.size() - 1;
    int n = T[0].size() - 1;

    if (rule == "bland")
    {
        for (int j = 0; j < n; j++)
            if (T[m][j] < -EPS)
                return j;

        return -1;
    }

    int col = -1;
    double best = -EPS;

    for (int j = 0; j < n; j++)
    {
        if (T[m][j] < best)
        {
            best = T[m][j];
            col = j;
        }
    }

    return col;
}

// Вибір ведучого рядка
int chooseRow(const vector<vector<double>>& T,
              int col)
{
    int m = T.size() - 1;
    int rhs = T[0].size() - 1;

    double best =
        numeric_limits<double>::infinity();

    int row = -1;

    for (int i = 0; i < m; i++)
    {
        if (T[i][col] > EPS)
        {
            double q =
                T[i][rhs] / T[i][col];

            if (q < best - EPS)
            {
                best = q;
                row = i;
            }
        }
    }

    return row;
}

// Друк симплекс-таблиці дробами
void printTable(const vector<vector<double>>& T,
                const vector<int>& basis,
                const vector<string>& names,
                int k)
{
    int m = T.size() - 1;
    int C = T[0].size();

    cout << "\nTable " << k << "\n";

    cout << left
         << setw(8) << "basis";

    for (int j = 0; j < C - 1; j++)
        cout << setw(12) << names[j];

    cout << setw(12) << "b" << endl;

    for (int i = 0; i < m; i++)
    {
        cout << left
             << setw(8)
             << names[basis[i]];

        for (int j = 0; j < C; j++)
            cout << setw(12)
                 << frac(T[i][j]);

        cout << endl;
    }

    cout << left
         << setw(8) << "Z";

    for (int j = 0; j < C; j++)
        cout << setw(12)
             << frac(T[m][j]);

    cout << endl;
}

// Поточна вершина симплекс-таблиці
Point currentPoint(
    const vector<vector<double>>& T,
    const vector<int>& basis)
{
    int rhs = T[0].size() - 1;

    Point p{0, 0};

    for (int i = 0;
         i < (int)basis.size();
         i++)
    {
        if (basis[i] == 0)
            p.x1 = T[i][rhs];

        if (basis[i] == 1)
            p.x2 = T[i][rhs];
    }

    return p;
}

// Симплекс Данцига або Бленда
SimplexResult runSimplex(
    vector<vector<double>> T,
    vector<int> basis,
    const vector<string>& names,
    string rule)
{
    SimplexResult result;

    int k = 0;

    result.path.push_back(
        currentPoint(T, basis)
    );

    printTable(T, basis, names, k);

    while (true)
    {
        int col =
            chooseColumn(T, rule);

        if (col == -1)
        {
            cout << "\nOPTIMUM\n";
            break;
        }

        int row =
            chooseRow(T, col);

        if (row == -1)
        {
            cout << "\nOBJECTIVE IS UNBOUNDED\n";

            result.ok = false;
            result.unbounded = true;

            return result;
        }

        cout << "\nEnter: "
             << names[col]
             << ", leave: "
             << names[basis[row]]
             << ", pivot = "
             << frac(T[row][col])
             << endl;

        pivot(T, basis, row, col);

        k++;

        result.path.push_back(
            currentPoint(T, basis)
        );

        printTable(T, basis, names, k);
    }

    int rhs = T[0].size() - 1;

    Point p =
        currentPoint(T, basis);

    result.x1 = p.x1;
    result.x2 = p.x2;
    result.z = T.back()[rhs];

    // Тіньові ціни з фінального Z-рядка
    for (int j = 2; j <= 4; j++)
        result.shadow.push_back(
            T.back()[j]
        );

    cout << "\nResult:\n";

    cout << "x1 = "
         << result.x1 << endl;

    cout << "x2 = "
         << result.x2 << endl;

    cout << "Z = "
         << result.z << endl;

    cout << "Shadow prices: ";

    for (int i = 0;
         i < (int)result.shadow.size();
         i++)
    {
        if (i)
            cout << "; ";

        cout << result.shadow[i];
    }

    cout << endl;

    return result;
}

// Перевірка допустимості точки
bool feasible(double x1,
              double x2,
              const vector<Constraint>& c)
{
    for (const auto& q : c)
    {
        if (q.a1*x1 +
            q.a2*x2 >
            q.b + 1e-7)
        {
            return false;
        }
    }

    return true;
}

// Пошук вершин області
vector<Point> findVertices(
    const vector<Constraint>& c)
{
    vector<Point> vertices;

    for (int i = 0;
         i < (int)c.size();
         i++)
    {
        for (int j = i + 1;
             j < (int)c.size();
             j++)
        {
            double det =
                c[i].a1*c[j].a2 -
                c[i].a2*c[j].a1;

            if (fabs(det) < EPS)
                continue;

            double x1 =
                (c[i].b*c[j].a2 -
                 c[i].a2*c[j].b) / det;

            double x2 =
                (c[i].a1*c[j].b -
                 c[i].b*c[j].a1) / det;

            if (!feasible(x1, x2, c))
                continue;

            bool duplicate = false;

            for (const Point& p : vertices)
            {
                if (hypot(
                    p.x1 - x1,
                    p.x2 - x2) < 1e-7)
                {
                    duplicate = true;
                }
            }

            if (!duplicate)
                vertices.push_back(
                    {x1, x2}
                );
        }
    }

    return vertices;
}

// Значення цільової функції
double Z(double x1, double x2)
{
    return 2*x1 + 4*x2;
}

// Двоїста задача з початкових коефіцієнтів
void printDual(
    const vector<vector<double>>& A,
    const vector<double>& b,
    const vector<double>& c,
    const SimplexResult& simplex)
{
    cout << "\n==============================\n";
    cout << "6. SHADOW PRICES / DUAL\n";
    cout << "==============================\n";

    cout << "y = (";

    for (int i = 0;
         i < (int)simplex.shadow.size();
         i++)
    {
        if (i)
            cout << "; ";

        cout << simplex.shadow[i];
    }

    cout << ")\n";

    cout << "Dual:\n";

    cout << "W = ";

    for (int i = 0;
         i < (int)b.size();
         i++)
    {
        if (i)
            cout << " + ";

        cout << b[i]
             << "*y"
             << i + 1;
    }

    cout << " -> min\n";

    for (int j = 0;
         j < (int)c.size();
         j++)
    {
        for (int i = 0;
             i < (int)A.size();
             i++)
        {
            if (i)
                cout << " + ";

            cout << A[i][j]
                 << "*y"
                 << i + 1;
        }

        cout << " >= "
             << c[j]
             << endl;
    }

    cout << "y >= 0\n";

    double W = 0;

    for (int i = 0;
         i < (int)b.size();
         i++)
    {
        W +=
            b[i] *
            simplex.shadow[i];
    }

    cout << "Check:\n";
    cout << "W = " << W << endl;
    cout << "Z = "
         << simplex.z
         << endl;

    cout << "Difference = "
         << fabs(W - simplex.z)
         << endl;
}

// Двофазний метод
TwoPhaseResult twoPhase()
{
    TwoPhaseResult result;

    cout << "\n==============================\n";
    cout << "7. TWO-PHASE METHOD\n";
    cout << "==============================\n";

    vector<string> names =
    {
        "x1", "x2",
        "s1", "s2", "s3",
        "a1"
    };

    vector<vector<double>> T =
    {
        {1, 2, -1, 0, 0, 1, 10},
        {1, 0,  0, 1, 0, 0,  8},
        {0, 1,  0, 0, 1, 0,  7},

        {-1, -2, 1, 0, 0, 0, -10}
    };

    vector<int> basis =
    {
        5, 3, 4
    };

    cout << "\nPHASE 1\n";

    int k = 0;

    printTable(T, basis, names, k);

    while (true)
    {
        int col =
            chooseColumn(T, "dantzig");

        if (col == -1)
            break;

        int row =
            chooseRow(T, col);

        if (row == -1)
        {
            cout << "\nOBJECTIVE IS UNBOUNDED\n";

            result.ok = false;
            return result;
        }

        cout << "\nEnter: "
             << names[col]
             << ", leave: "
             << names[basis[row]]
             << endl;

        pivot(T, basis, row, col);

        k++;

        printTable(T, basis, names, k);
    }

    double phase1 =
        T.back().back();

    cout << "\nPhase 1 result = "
         << phase1
         << endl;

    // Перевірка допустимості після Phase 1
    if (fabs(phase1) > 1e-7)
    {
        cout << "NO FEASIBLE SOLUTION\n";

        result.ok = false;
        return result;
    }

    cout << "Phase 1 check: OK\n";

    // Видаляємо штучну змінну
    for (auto& row : T)
        row.erase(row.begin() + 5);

    names.erase(names.begin() + 5);

    // Ціль Phase 2: max(-W)
    T.back() =
    {
        2, 8, 0, 0, 0, 0
    };

    // Канонізуємо Z-рядок
    for (int i = 0; i < 3; i++)
    {
        int bj = basis[i];

        double q =
            T.back()[bj];

        if (fabs(q) > EPS)
        {
            for (int j = 0;
                 j < (int)T[0].size();
                 j++)
            {
                T.back()[j] -=
                    q * T[i][j];
            }
        }
    }

    cout << "\nPHASE 2\n";

    k = 0;

    printTable(T, basis, names, k);

    while (true)
    {
        int col =
            chooseColumn(T, "dantzig");

        if (col == -1)
            break;

        int row =
            chooseRow(T, col);

        if (row == -1)
        {
            cout << "\nOBJECTIVE IS UNBOUNDED\n";

            result.ok = false;
            return result;
        }

        cout << "\nEnter: "
             << names[col]
             << ", leave: "
             << names[basis[row]]
             << endl;

        pivot(T, basis, row, col);

        k++;

        printTable(T, basis, names, k);
    }

    int rhs =
        T[0].size() - 1;

    Point p =
        currentPoint(T, basis);

    result.x1 = p.x1;
    result.x2 = p.x2;
    result.W = -T.back()[rhs];

    cout << "\nResult part 2:\n";

    cout << "x1 = "
         << result.x1 << endl;

    cout << "x2 = "
         << result.x2 << endl;

    cout << "W = "
         << result.W << endl;

    return result;
}

// Стіна для методу Розена
struct RWall
{
    double a1, a2, b;
    string name;
};

// Значення обмеження
double RG(const RWall& w,
          double x1,
          double x2)
{
    return w.a1*x1 +
           w.a2*x2 -
           w.b;
}

// Градієнт F=-Z
void Rgrad(double& g1,
           double& g2)
{
    g1 = -2;
    g2 = -4;
}

// Перевірка активної стіни
bool RisActive(const vector<int>& I,
               int j)
{
    return find(
        I.begin(),
        I.end(),
        j
    ) != I.end();
}

// Напрямок Розена
void Rdirection(
    const vector<RWall>& walls,
    const vector<int>& I,
    double& d1,
    double& d2)
{
    double g1, g2;
    Rgrad(g1, g2);

    if (I.empty())
    {
        d1 = -g1;
        d2 = -g2;
        return;
    }

    if (I.size() == 1)
    {
        const RWall& a =
            walls[I[0]];

        double n2 =
            a.a1*a.a1 +
            a.a2*a.a2;

        double q =
            (a.a1*g1 +
             a.a2*g2) / n2;

        d1 =
            -(g1 - q*a.a1);

        d2 =
            -(g2 - q*a.a2);

        return;
    }

    d1 = 0;
    d2 = 0;
}

// Множники Розена
vector<double> Rmultipliers(
    const vector<RWall>& walls,
    const vector<int>& I)
{
    vector<double> u;

    double g1, g2;
    Rgrad(g1, g2);

    if (I.empty())
        return u;

    if (I.size() == 1)
    {
        const RWall& a =
            walls[I[0]];

        double n2 =
            a.a1*a.a1 +
            a.a2*a.a2;

        double v =
            -(a.a1*g1 +
              a.a2*g2) / n2;

        u.push_back(v);
        return u;
    }

    const RWall& a =
        walls[I[0]];

    const RWall& b =
        walls[I[1]];

    double m11 =
        a.a1*a.a1 +
        a.a2*a.a2;

    double m12 =
        a.a1*b.a1 +
        a.a2*b.a2;

    double m22 =
        b.a1*b.a1 +
        b.a2*b.a2;

    double y1 =
        a.a1*g1 +
        a.a2*g2;

    double y2 =
        b.a1*g1 +
        b.a2*g2;

    double det =
        m11*m22 -
        m12*m12;

    double u1 =
        -(m22*y1 -
          m12*y2) / det;

    double u2 =
        -(-m12*y1 +
          m11*y2) / det;

    u.push_back(u1);
    u.push_back(u2);

    return u;
}

// Метод Розена
RosenResult rosenLP()
{
    RosenResult result;

    cout << "\n==============================\n";
    cout << "8. ROSEN METHOD\n";
    cout << "==============================\n";

    vector<RWall> walls =
    {
        { 1,  0,  3, "x1 <= 3" },
        { 0,  1,  8, "x2 <= 8" },
        { 4,  3, 28, "4x1+3x2 <= 28" },
        {-1,  0,  0, "x1 >= 0" },
        { 0, -1,  0, "x2 >= 0" }
    };

    double x1 = 0;
    double x2 = 0;

    vector<int> I =
    {
        3, 4
    };

    result.path.push_back(
        {x1, x2}
    );

    int k = 0;

    cout << left
         << setw(5)  << "k"
         << setw(24) << "x"
         << setw(18) << "active"
         << setw(24) << "d"
         << setw(12) << "hmax"
         << setw(12) << "Z"
         << endl;

    while (k < 20)
    {
        double d1, d2;

        Rdirection(
            walls,
            I,
            d1,
            d2
        );

        double n =
            hypot(d1, d2);

        if (n < EPS)
        {
            vector<double> u =
                Rmultipliers(
                    walls, I
                );

            int pos = -1;
            double minU = 0;

            for (int i = 0;
                 i < (int)u.size();
                 i++)
            {
                if (u[i] < minU - EPS)
                {
                    minU = u[i];
                    pos = i;
                }
            }

            if (pos == -1)
            {
                result.x1 = x1;
                result.x2 = x2;
                result.z = Z(x1, x2);
                result.u = u;

                cout << "\nSTOP\n";

                cout << "x* = ("
                     << result.x1
                     << "; "
                     << result.x2
                     << ")\n";

                cout << "Z* = "
                     << result.z
                     << endl;

                cout << "u = (";

                for (int i = 0;
                     i < (int)u.size();
                     i++)
                {
                    if (i)
                        cout << "; ";

                    cout << u[i];
                }

                cout << ")\n";

                cout << "Active walls:\n";

                for (int j : I)
                    cout << "  "
                         << walls[j].name
                         << endl;

                break;
            }

            cout << "Release: "
                 << walls[I[pos]].name
                 << ", u = "
                 << u[pos]
                 << endl;

            I.erase(
                I.begin() + pos
            );

            continue;
        }

        double hmax =
            numeric_limits<double>
            ::infinity();

        int jhit = -1;

        for (int j = 0;
             j < (int)walls.size();
             j++)
        {
            if (RisActive(I, j))
                continue;

            double ad =
                walls[j].a1*d1 +
                walls[j].a2*d2;

            if (ad > EPS)
            {
                double h =
                    (walls[j].b -
                     walls[j].a1*x1 -
                     walls[j].a2*x2)
                    / ad;

                if (h < hmax)
                {
                    hmax = h;
                    jhit = j;
                }
            }
        }

        string act = "{";

        for (int i = 0;
             i < (int)I.size();
             i++)
        {
            if (i)
                act += ",";

            act +=
                to_string(I[i] + 1);
        }

        act += "}";

        cout << left
             << setw(5) << k
             << setw(24)
             << ("(" +
                 to_string(x1) +
                 ";" +
                 to_string(x2) +
                 ")")
             << setw(18) << act
             << setw(24)
             << ("(" +
                 to_string(d1) +
                 ";" +
                 to_string(d2) +
                 ")")
             << setw(12) << hmax
             << setw(12) << Z(x1,x2)
             << endl;

        x1 += hmax*d1;
        x2 += hmax*d2;

        if (jhit != -1)
        {
            double gj =
                RG(
                    walls[jhit],
                    x1, x2
                );

            double n2 =
                walls[jhit].a1 *
                walls[jhit].a1 +
                walls[jhit].a2 *
                walls[jhit].a2;

            x1 -=
                gj/n2 *
                walls[jhit].a1;

            x2 -=
                gj/n2 *
                walls[jhit].a2;

            I.push_back(jhit);
        }

        result.path.push_back(
            {x1, x2}
        );

        k++;
    }

    return result;
}

int main()
{
    cout << fixed
         << setprecision(6);

    cout << "==============================\n";
    cout << "1. VARIANT 15\n";
    cout << "==============================\n";

    vector<vector<double>> A =
    {
        {1, 0},
        {0, 1},
        {4, 3}
    };

    vector<double> b =
    {
        3, 8, 28
    };

    vector<double> c =
    {
        2, 4
    };

    cout << "Z = "
         << c[0] << "*x1 + "
         << c[1] << "*x2 -> max\n";

    for (int i = 0;
         i < (int)A.size();
         i++)
    {
        cout << A[i][0]
             << "*x1 + "
             << A[i][1]
             << "*x2 <= "
             << b[i]
             << endl;
    }

    // Додаємо невід'ємність для пошуку вершин
    vector<Constraint> walls =
    {
        { 1,  0,  3},
        { 0,  1,  8},
        { 4,  3, 28},
        {-1,  0,  0},
        { 0, -1,  0}
    };

    cout << "\n==============================\n";
    cout << "2. VERTICES\n";
    cout << "==============================\n";

    vector<Point> vertices =
        findVertices(walls);

    for (const Point& p : vertices)
    {
        cout << "("
             << frac(p.x1)
             << ";"
             << frac(p.x2)
             << ")  Z = "
             << frac(Z(p.x1,p.x2))
             << endl;
    }

    vector<string> names =
    {
        "x1", "x2",
        "s1", "s2", "s3"
    };

    vector<vector<double>> T =
    {
        {1, 0, 1, 0, 0, 3},
        {0, 1, 0, 1, 0, 8},
        {4, 3, 0, 0, 1, 28},

        {-2, -4, 0, 0, 0, 0}
    };

    vector<int> basis =
    {
        2, 3, 4
    };

    cout << "\n==============================\n";
    cout << "3-4. DANTZIG SIMPLEX\n";
    cout << "==============================\n";

    SimplexResult dantzig =
        runSimplex(
            T,
            basis,
            names,
            "dantzig"
        );

    cout << "\n==============================\n";
    cout << "5. BLAND RULE\n";
    cout << "==============================\n";

    SimplexResult bland =
        runSimplex(
            T,
            basis,
            names,
            "bland"
        );

    printDual(
        A,
        b,
        c,
        dantzig
    );

    TwoPhaseResult part2 =
        twoPhase();

    RosenResult rosen =
        rosenLP();

    cout << "\nSimplex Dantzig path:\n";

    for (int i = 0;
         i < (int)dantzig.path.size();
         i++)
    {
        if (i)
            cout << " -> ";

        cout << "("
             << frac(dantzig.path[i].x1)
             << ";"
             << frac(dantzig.path[i].x2)
             << ")";
    }

    cout << endl;

    cout << "Rosen path:\n";

    for (int i = 0;
         i < (int)rosen.path.size();
         i++)
    {
        if (i)
            cout << " -> ";

        cout << "("
             << frac(rosen.path[i].x1)
             << ";"
             << frac(rosen.path[i].x2)
             << ")";
    }

    cout << endl;

    cout << "Shadow prices from simplex: (";

    for (int i = 0;
         i < (int)dantzig.shadow.size();
         i++)
    {
        if (i)
            cout << "; ";

        cout << dantzig.shadow[i];
    }

    cout << ")\n";

    cout << "\n==============================\n";
    cout << "SUMMARY\n";
    cout << "==============================\n";

    cout << "Part 1:\n";

    cout << "x* = ("
         << dantzig.x1
         << "; "
         << dantzig.x2
         << ")\n";

    cout << "Z* = "
         << dantzig.z
         << endl;

    cout << "shadow prices = (";

    for (int i = 0;
         i < (int)dantzig.shadow.size();
         i++)
    {
        if (i)
            cout << "; ";

        cout << dantzig.shadow[i];
    }

    cout << ")\n";

    cout << "\nPart 2:\n";

    cout << "x* = ("
         << part2.x1
         << "; "
         << part2.x2
         << ")\n";

    cout << "W* = "
         << part2.W
         << endl;

    return 0;
}