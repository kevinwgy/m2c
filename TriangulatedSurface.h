/************************************************************************
 * Copyright © 2020 The Multiphysics Modeling and Computation (M2C) Lab
 * <kevin.wgy@gmail.com> <kevinw3@vt.edu>
 ************************************************************************/

#ifndef _TRIANGULATED_SURFACE_H_
#define _TRIANGULATED_SURFACE_H_
#include <Vector3D.h>
#include <set>
#include <vector>

/*****************************************************************************
 * A utility class to store a triangulated surface (including the degenerate 
 * scenario of a set of line segments in the x-y plane; but cannot have both
 * triangles and line segments)
 *****************************************************************************/
struct TriangulatedSurface {

  bool degenerate; //!< line segments in 2D (x-y)

  std::vector<Vec3D> X0;   //!< Original config. (for points in 2D: z-coord = 0)
  std::vector<Vec3D> X;    //!< Current config. (for point in 2D: z-coord = 0)
  std::vector<Vec3D> Udot; //!< Velocity vector

  std::vector<Int3> elems; //!< line segment is recognized as a triangle with node2 = node3

  //! number of active nodes and elements (not equal to the size of X0, elems in case of fracture)
  int active_nodes;
  int active_elems;

  //!< integer tags, can be used for various purposes
  std::vector<int> nodetag;
  std::vector<int> elemtag; //!<-1: unused; 0: default, 1: dropped, ... (may be undefined)

  std::vector<Vec3D> elemNorm;
  std::vector<double> elemArea;
  std::vector<std::set<int> > node2node;
  std::vector<std::set<int> > node2elem;
  std::vector<std::set<int> > elem2elem;

  TriangulatedSurface(bool degen_ = false) : degenerate(degen_), active_nodes(0), active_elems(0) { }

  TriangulatedSurface(std::vector<Vec3D> &X_, std::vector<Int3>& e_, bool degen_ = false) 
      : degenerate(degen_), X(X_), elems(e_) {
    active_nodes = X.size();
    active_elems = elems.size();
    nodetag.assign(X.size(),0);
    elemtag.assign(elems.size(),0);
    BuildConnectivities();
    CalculateNormalsAndAreas();
  }

  ~TriangulatedSurface() {} 

  TriangulatedSurface &operator=(const TriangulatedSurface &S2); //!< copy all members of S2

  void Append(const TriangulatedSurface &S2); //!< append S2 at the end (node2node, etc. updated)

  void BuildConnectivities();
  void CalculateNormalsAndAreas(); //!< calculate the normal and area of each element

  bool CheckSurfaceOrientation(); //!<  check whether all the elements have consistent normal directions
  bool CheckSurfaceClosedness(); //!< check whether this is a closed surface
  bool CheckSurfaceOrientationAndClosedness(); //!< more efficient that calling the above two functions seperately

  void WriteSurfaceToFile(const char *filename, const char *nodes_name = "MyNodes", 
                          const char *elems_name = "MyElems"); //!< Writing 'X' instead of 'X0'
  void WriteSelectedElementsToFile(std::vector<int>& elem_tags, const char *filename,
                                   const char *nodes_name = "MyNodes",
                                   const char *elems_name = "MyElems"); //!< Writing 'X' instead of 'X0'

};

#endif
