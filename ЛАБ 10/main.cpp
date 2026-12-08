#include <iostream>
#include <iomanip>
#include <cmath>
#include <string>
using namespace std;

enum FuncType
{
    QUAD,
    NONSMOOTH,
    ROSENBROCK
};

struct Result
{
    string name;
    double x1, x2, f;
    int basePoints;
    int nf;
};

FuncType typeF;
int NF = 0;

// Обчислення функції
double F(double x1, double x2)
{
    NF++;

    if (typeF == QUAD)
    {
        return 4*x1*x1 + 3*x2*x2
             + 2*x1*x2 - 18*x1 + 12*x2;
    }

    if (typeF == NONSMOOTH)
    {
        return 2*fabs(x1 - 1)
             + 3*fabs(x2 + 2)
             + 0.5*(x1 - 1)*(x1 - 1);
    }

    return (1 - x1)*(1 - x1)
         + 100*(x2 - x1*x1)*(x2 - x1*x1);
}

// Значення без збільшення NF
double Fraw(double x1, double x2)
{
    if (typeF == QUAD)
    {
        return 4*x1*x1 + 3*x2*x2
             + 2*x1*x2 - 18*x1 + 12*x2;
    }

    if (typeF == NONSMOOTH)
    {
        return 2*fabs(x1 - 1)
             + 3*fabs(x2 + 2)
             + 0.5*(x1 - 1)*(x1 - 1);
    }

    return (1 - x1)*(1 - x1)
         + 100*(x2 - x1*x1)*(x2 - x1*x1);
}

// Дослідницький пошук
void explore(double y1, double y2,
             double Fy, double d,
             double &z1, double &z2,
             double &Fz)
{
    z1 = y1;
    z2 = y2;
    Fz = Fy;

    double f = F(z1 + d, z2);

    if (f < Fz)
    {
        z1 += d;
        Fz = f;
    }
    else
    {
        f = F(z1 - d, z2);

        if (f < Fz)
        {
            z1 -= d;
            Fz = f;
        }
    }

    f = F(z1, z2 + d);

    if (f < Fz)
    {
        z2 += d;
        Fz = f;
    }
    else
    {
        f = F(z1, z2 - d);

        if (f < Fz)
        {
            z2 -= d;
            Fz = f;
        }
    }
}

// Хук-Дживс
Result hookeJeeves(string name,
                   FuncType type,
                   double start1,
                   double start2,
                   double d0,
                   double eps,
                   bool print)
{
    typeF = type;
    NF = 0;

    double x1 = start1;
    double x2 = start2;

    double Fb = F(x1, x2);

    double y1 = x1;
    double y2 = x2;
    double Fy = Fb;

    double d = d0;

    bool pattern = false;

    int k = 0;

    if (print)
    {
        cout << "\n" << name << endl;
        cout << "Start = (" << x1 << "; " << x2 << ")" << endl;
        cout << "Delta0 = " << d0 << ", eps = " << eps << endl << endl;
    }

    while (true)
    {
        double z1, z2, Fz;

        explore(
            y1, y2,
            Fy, d,
            z1, z2,
            Fz
        );

        if (Fz < Fb)
        {
            double old1 = x1;
            double old2 = x2;

            x1 = z1;
            x2 = z2;
            Fb = Fz;

            y1 = x1 + (x1 - old1);
            y2 = x2 + (x2 - old2);

            Fy = F(y1, y2);

            k++;
            pattern = true;

            if (print)
            {
                cout << "Base " << k
                     << ": (" << x1
                     << "; " << x2
                     << "), F = " << Fb
                     << ", NF = " << NF
                     << endl;
            }
        }
        else
        {
            if (pattern)
            {
                y1 = x1;
                y2 = x2;
                Fy = Fb;

                pattern = false;

                if (print)
                    cout << "Return to base" << endl;
            }
            else
            {
                d /= 2.0;

                if (print)
                    cout << "Delta = " << d << endl;

                if (d < eps)
                    break;

                y1 = x1;
                y2 = x2;
                Fy = Fb;
            }
        }
    }

    Result r;

    r.name = name;
    r.x1 = x1;
    r.x2 = x2;
    r.f = Fraw(x1, x2);
    r.basePoints = k;
    r.nf = NF;

    if (print)
    {
        cout << "\nResult:" << endl;
        cout << "x* = (" << r.x1 << "; " << r.x2 << ")" << endl;
        cout << "F = " << r.f << endl;
        cout << "Base points = " << r.basePoints << endl;
        cout << "NF = " << r.nf << endl;
    }

    return r;
}

int main()
{
    cout << fixed << setprecision(6);

    // Своя функція, Delta0 = 1
    Result r1 =
        hookeJeeves(
            "1. Variant 15, Delta0 = 1",
            QUAD,
            9, 0,
            1.0,
            0.01,
            true
        );

    // Своя функція, Delta0 = 0.7
    Result r2 =
        hookeJeeves(
            "2. Variant 15, Delta0 = 0.7",
            QUAD,
            9, 0,
            0.7,
            0.01,
            true
        );

    // Негладка функція
    Result r3 =
        hookeJeeves(
            "3. Nonsmooth G",
            NONSMOOTH,
            5, -3,
            1.0,
            0.01,
            true
        );

    // Rosenbrock eps = 0.01
    Result r4 =
        hookeJeeves(
            "4. Rosenbrock, eps = 0.01",
            ROSENBROCK,
            -1.2, 1,
            1.0,
            0.01,
            true
        );

    // Rosenbrock eps = 0.0001
    Result r5 =
        hookeJeeves(
            "5. Rosenbrock, eps = 0.0001",
            ROSENBROCK,
            -1.2, 1,
            1.0,
            0.0001,
            true
        );

    // Зведена таблиця
    cout << "\nSUMMARY\n";

    cout << left
         << setw(32) << "Task"
         << setw(13) << "x1"
         << setw(13) << "x2"
         << setw(15) << "F"
         << setw(12) << "Base"
         << "NF"
         << endl;

    Result arr[5] = {r1, r2, r3, r4, r5};

    for (int i = 0; i < 5; i++)
    {
        cout << left
             << setw(32) << arr[i].name
             << setw(13) << arr[i].x1
             << setw(13) << arr[i].x2
             << setw(15) << arr[i].f
             << setw(12) << arr[i].basePoints
             << arr[i].nf
             << endl;
    }

    return 0;
}