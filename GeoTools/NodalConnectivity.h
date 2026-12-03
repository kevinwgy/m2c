/************************************************************************
 * Copyright © 2020 The Multiphysics Modeling and Computation (M2C) Lab
 * <kevin.wgy@gmail.com> <kevinw3@vt.edu>
 ************************************************************************/
#pragma once

#include<GeoTools.h>
#include<vector>

namespace GeoTools {

/************************************************************
 * Given the indices (i,j,k) of a set of nodes, find certain
 * connected subsets.
 * Note: This class is designed to process small sets of nodes. For a large number of nodes, sort them and
 *       write your own function to process them.
 ***********************************************************/

class NodalConnectivity {

  static void CheckNeighbors(std::vector<Int3>& nodes, Int3 &n, std::vector<Int3> (&neighs)[3]);

public:
  //! Given a set of nodes, find connected paths comprised of three nodes
  static int FindPathsOfThree(std::vector<Int3>& nodes, std::vector<std::vector<Int3> >& paths);

  //! Given a set of nodes, find connected paths of three that forms a triangle
  static int FindTriangles(std::vector<Int3>& nodes, std::vector<std::vector<Int3> >& triangles);

  //! Given a set of nodes, find neighboring four that forms a tetrahedron (within each rectangular box)
  static int FindTetrahedrons(std::vector<Int3>& nodes, std::vector<std::vector<Int3> >& tets);
};

//------------------------------------------------------------------------------
//------------------------------------------------------------------------------

inline void
NodalConnectivity::CheckNeighbors(std::vector<Int3>& nodes, Int3 &n, std::vector<Int3> (&neighs)[3])
{
  //neighs[0,1,2]: 0: i-1,i+1, 1: j-1,j+1, 2, k-1,k+1
  auto found = [](std::vector<Int3>& mynodes, int i, int j, int k) {
    if(std::find(mynodes.begin(), mynodes.end(), Int3(i,j,k)) != mynodes.end())
      return true;
    else
      return false;
  };

  for(int i=0; i<3; i++)
    neighs[i].clear();

  if(found(nodes, n[0]-1, n[1], n[2]))  neighs[0].push_back(Int3(n[0]-1, n[1], n[2]));
  if(found(nodes, n[0]+1, n[1], n[2]))  neighs[0].push_back(Int3(n[0]+1, n[1], n[2]));
  if(found(nodes, n[0], n[1]-1, n[2]))  neighs[1].push_back(Int3(n[0], n[1]-1, n[2]));
  if(found(nodes, n[0], n[1]+1, n[2]))  neighs[1].push_back(Int3(n[0], n[1]+1, n[2]));
  if(found(nodes, n[0], n[1], n[2]-1))  neighs[2].push_back(Int3(n[0], n[1], n[2]-1));
  if(found(nodes, n[0], n[1], n[2]+1))  neighs[2].push_back(Int3(n[0], n[1], n[2]+1));
}

//------------------------------------------------------------------------------

inline int
NodalConnectivity::FindPathsOfThree(std::vector<Int3>& nodes, std::vector<std::vector<Int3> >& paths)
{
  paths.clear();
  
  std::vector<Int3> neighs[3];  //0: i-1,i+1, 1: j-1,j+1, 2, k-1,k+1

  for(auto&& n : nodes) {
    CheckNeighbors(nodes, n, neighs);

    // straight paths
    for(int d=0; d<3; d++)
      if(neighs[d].size()==2)
        paths.push_back({neighs[d][0], n, neighs[d][1]});
    // bent paths
    for(int d1=0; d1<3; d1++)
      for(int d2=d1+1; d2<3; d2++)
        for(const auto &p : neighs[d1])
          for(const auto &q : neighs[d2])
            paths.push_back({p, n, q});
  }

  return (int)paths.size();
}

//------------------------------------------------------------------------------

inline int
NodalConnectivity::FindTriangles(std::vector<Int3>& nodes, std::vector<std::vector<Int3> >& triangles)
{
  triangles.clear();

  std::vector<Int3> neighs[3];  //0: i-1,i+1, 1: j-1,j+1, 2, k-1,k+1
  
  for(auto&& n : nodes) {
    CheckNeighbors(nodes, n, neighs);

    // triangles
    for(int d1=0; d1<3; d1++)
      for(int d2=d1+1; d2<3; d2++)
        for(const auto &p : neighs[d1])
          for(const auto &q : neighs[d2])
            triangles.push_back({p, n, q});
  }

  return (int)triangles.size();
}

//------------------------------------------------------------------------------

inline int
NodalConnectivity::FindTetrahedrons(std::vector<Int3>& nodes, std::vector<std::vector<Int3> >& tets)
{
  tets.clear();
  
  std::vector<Int3> neighs[3];  //0: i-1,i+1, 1: j-1,j+1, 2, k-1,k+1
  std::vector<Int3> neighs2[3];

  for(auto&& n : nodes) {

    CheckNeighbors(nodes, n, neighs);

    // Type A: Three orthogonal edges sharing a common node.
    for(const auto &p : neighs[0])
      for(const auto &q : neighs[1])
        for(const auto &r : neighs[2])
          tets.push_back({n, p, q, r});

    // Type B: A path of four nodes with three orthogonal edges.
    // n and m are the two middle nodes of the path.
    for(int d=0; d<3; d++) {
      for(auto &m : neighs[d]) {

        // Only consider middle edges in positive directions
        // to avoid counting the same path twice.
        if(m[d] < n[d])
          continue;

        CheckNeighbors(nodes, m, neighs2);

        // The three edges must follow three different axes.
        for(int d1=0; d1<3; d1++) {
          if(d1 == d)
            continue;

          int d2 = 3 - d - d1;

          for(const auto &p : neighs[d1])
            for(const auto &q : neighs2[d2])
              tets.push_back({p, n, m, q});
        }
      }
    }
  }

  return (int)tets.size();
}

//------------------------------------------------------------------------------



}; //end of namespace
