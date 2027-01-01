SetFactory("OpenCASCADE");
Box(1) = {0,0,0,0.5,1,1};
Box(2) = {0.5,0,0,0.5,1,1};
BooleanFragments{ Volume{1}; Delete; }{ Volume{2}; Delete; }
eps=1e-6;
left() = Volume In BoundingBox{-eps,-eps,-eps,0.5+eps,1+eps,1+eps};
right() = Volume In BoundingBox{0.5-eps,-eps,-eps,1+eps,1+eps,1+eps};
hot() = Surface In BoundingBox{-eps,-eps,-eps,eps,1+eps,1+eps};
joint() = Surface In BoundingBox{0.5-eps,-eps,-eps,0.5+eps,1+eps,1+eps};
cold() = Surface In BoundingBox{1-eps,-eps,-eps,1+eps,1+eps,1+eps};
Physical Volume("layer one",11) = {left()};
Physical Volume("layer two",22) = {right()};
Physical Surface("hot",101) = {hot()};
Physical Surface("joint",77) = {joint()};
Physical Surface("cold",102) = {cold()};
Mesh.CharacteristicLengthMin = 0.25;
Mesh.CharacteristicLengthMax = 0.25;
Mesh.Algorithm3D = 1;
Mesh.ElementOrder=1;
