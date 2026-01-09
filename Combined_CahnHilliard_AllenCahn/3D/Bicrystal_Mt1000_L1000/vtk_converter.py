import numpy as np
import vtk
from vtk.util import numpy_support as ns

# Parameters
NX, NY, NZ = 256, 128, 128
dtype = np.float32
nfiles = 11
timestep =5

# Create vtkImageData
imageData = vtk.vtkImageData()
imageData.SetDimensions(NX, NY, NZ)
imageData.SetOrigin(0.0, 0.0, 0.0)
imageData.SetSpacing(1.0, 1.0, 1.0)

for i in range(0,nfiles):
    # Read and reshape
    filename = "new_data_256_128_128/c_new_"+f"{i*timestep}"+".bin"
    data = np.fromfile(filename, dtype=dtype)
    print (data.size)
    data = data.reshape((NX, NY, NZ),order='C')  # adjust order as needed

    # Convert numpy to VTK array
    vtk_data = ns.numpy_to_vtk(num_array=data.ravel(order='C'), deep=True, array_type=vtk.VTK_FLOAT)
    vtk_data.SetName("field")
    imageData.GetPointData().SetScalars(vtk_data)

    # Write to file
    writer = vtk.vtkXMLImageDataWriter()
    writer.SetFileName(filename+".vti")
    writer.SetInputData(imageData)
    writer.Write()








