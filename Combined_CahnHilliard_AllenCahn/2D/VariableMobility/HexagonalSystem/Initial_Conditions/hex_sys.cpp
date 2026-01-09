#include <iostream>
#include <cmath>
#include <vector>
#include <fstream>

using namespace std;

const float a =200.0;

bool gid(int x, int y, int cx, int cy)
{
    float dx = abs(x - cx);
    float dy = abs(y - cy);
    const float sqrt3 = sqrt(3.0);
    return ( (dx<=(sqrt3*a)/2) && (dy<=a) && ((dx/sqrt3)+dy<=a) );
}

int main()
{   cout<<sqrt(3.0)<<endl;
    int NX = int(2 * sqrt(3.0) * a);
    int NY = 3*a;
    cout<<NX<<endl;
    cout<<NY<<endl;
    vector<float> orientation(NX * NY * 4, 0.0);

    cout<<orientation.size()<<"\n";
    float c1x = NX / 2, c1y = NY / 2;
    float c2x = 0, c2y = NY / 2 ;
    float c3x = NX , c3y = NY / 2 ;
    float c4x = (3 * NX) / 4 , c4y = 0;
    float c5x = (3 * NX) / 4 , c5y = NY;
    float c6x = NX / 4 , c6y = 0;
    float c7x = NX / 4 , c7y = NY;

    cout<<c1x<<" "<<c1y<<endl;
    cout<<c2x<<" "<<c2y<<endl;
    cout<<c3x<<" "<<c3y<<endl;
    cout<<c4x<<" "<<c4y<<endl;
    cout<<c5x<<" "<<c5y<<endl;
    cout<<c6x<<" "<<c6y<<endl;
    cout<<c7x<<" "<<c7y<<endl;

    for (int i = 0; i < NX * NY; i++)
    {
        int x = i % NX;
        int y = i / NX;

        if (gid(x, y, c1x, c1y))
            orientation[0 * NX * NY + i] = 1; // n1
        else if (gid(x, y, c2x, c2y) || gid(x, y, c3x, c3y))
            orientation[1 * NX * NY + i] = 1; // n2
        else if (gid(x, y, c4x, c4y) || gid(x, y, c5x, c5y))
            orientation[2 * NX * NY + i] = 1; // n3
        else if (gid(x, y, c6x, c6y) || gid(x, y, c7x, c7y))
            orientation[3 * NX * NY + i] = 1; // n4
    }

    // Save orientation data to binary file
    ofstream orientFile("orientation.bin", ios::binary);
    if (!orientFile)
    {
        cerr << "Error opening orientation.bin for writing!" << endl;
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
