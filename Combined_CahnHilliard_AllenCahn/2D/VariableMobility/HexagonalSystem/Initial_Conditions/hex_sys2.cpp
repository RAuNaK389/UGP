#include <iostream>
#include <cmath>
#include <vector>
#include <fstream>

using namespace std;

const float a = 200.0;

bool gid(int x, int y, float cx, float cy, float a)
{
    float dx = abs(x - cx);
    float dy = abs(y - cy);
    const float sqrt3 = sqrt(3.0);
    return ((dx <= (sqrt3 * a) / 2) && (dy <= a) && ((dx / sqrt3) + dy <= a));
}
float dist(float x, float y, float cx, float cy)
{
    return sqrt((cx - x) * (cx - x) + (cy - y) * (cy - y));
}
int main()
{
    cout << sqrt(3.0) << endl;
    float nx = 2 * sqrt(3.0) * a;
    float ny = 3 * a;
    int NX = int(nx) + 1;
    int NY = int(ny);
    cout << NX << endl;
    cout << NY << endl;
    vector<float> orientation(NX * NY * 4, 0.0);
    float a1 = 0.80 * a;

    cout << orientation.size() << "\n";
    float c1x = nx / 2, c1y = ny / 2;
    float c2x = 0, c2y = ny / 2;
    float c3x = nx, c3y = ny / 2;
    float c4x = (3 * nx) / 4, c4y = 0;
    float c5x = (3 * nx) / 4, c5y = ny;
    float c6x = nx / 4, c6y = 0;
    float c7x = nx / 4, c7y = ny;

    cout << c1x << " " << c1y << endl;
    cout << c2x << " " << c2y << endl;
    cout << c3x << " " << c3y << endl;
    cout << c4x << " " << c4y << endl;
    cout << c5x << " " << c5y << endl;
    cout << c6x << " " << c6y << endl;
    cout << c7x << " " << c7y << endl;

    for (int i = 0; i < NX * NY; i++)
    {
        int x = i % NX;
        int y = i / NX;

        if (gid(x, y, c1x, c1y, a1))
            orientation[0 * NX * NY + i] = 1; // n1
        else if (gid(x, y, c2x, c2y, a) || gid(x, y, c3x, c3y, a))
            orientation[1 * NX * NY + i] = 1; // n2
        else if (gid(x, y, c4x, c4y, a) || gid(x, y, c5x, c5y, a))
            orientation[2 * NX * NY + i] = 1; // n3
        else if (gid(x, y, c6x, c6y, a) || gid(x, y, c7x, c7y, a))
            orientation[3 * NX * NY + i] = 1; // n4
    }
    for (int i = 0; i < NX * NY; i++)
    {
        int x = i % NX;
        int y = i / NX;
        if (orientation[0 * NX * NY + i] == 0 && orientation[1 * NX * NY + i] == 0 && orientation[2 * NX * NY + i] == 0 && orientation[3 * NX * NY + i] == 0)
        {
            float d2 = fmin(dist(x, y, c2x, c2y), dist(x, y, c3x, c3y));
            float d3 = fmin(dist(x, y, c4x, c4y), dist(x, y, c5x, c5y));
            float d4 = fmin(dist(x, y, c7x, c7y), dist(x, y, c6x, c6y));
            float min1 = fmin(d2, d3);
            float min2 = fmin(d4, d3);
            float mini = fmin(min1, min2);
            if (mini == d2)
                orientation[1 * NX * NY + i] = 1; // n2
            else if (mini == d3)
                orientation[2 * NX * NY + i] = 1; // n3
            else if (mini == d4)
                orientation[3 * NX * NY + i] = 1; // n4
        }
    }
    // Save orientation data to binary file
    ofstream orientFile("orientation2_v2.bin", ios::binary);
    if (!orientFile)
    {
        cerr << "Error opening orientation2.bin for writing!" << endl;
        return 1;
    }

    orientFile.write(reinterpret_cast<const char *>(&NX), sizeof(int));
    orientFile.write(reinterpret_cast<const char *>(&NY), sizeof(int));
    orientFile.write(reinterpret_cast<const char *>(orientation.data()), orientation.size() * sizeof(float));
    orientFile.close();

    cout << "Composition and orientation data saved successfully!" << endl;

    return 0;
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
