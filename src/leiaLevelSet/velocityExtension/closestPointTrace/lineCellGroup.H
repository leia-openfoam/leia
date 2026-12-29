/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.
Class
Class
    Foam::lineCellGroup

Description
    The cell data that a line of grad(psi) reads, for the cells of a group of
    ranks: psi, the quadratic of psi, the cell size, the faces with their
    neighbour cells, and the points that stop a line (STATUS.md 11.49 item 150).

    The group is this rank alone, or all ranks of this machine. In the second
    case every rank writes the data of its own cells into shared memory, and
    each rank of the group reads the cells of the others without a message.
    The numbers are copies, so a line gives the same bits on every rank.

    THE ORDER OF THE CALLS, all collective:
        setMesh()       the faces, only if the mesh of a rank changed
        publish(...)    the fields of this step
        publishSinks()  the stopping points
        start(cells)    the cells that ask for a line; after it, the data of
                        the group are complete. Everybody can take() cells.
    A collective operation has to follow the last read, before the next
    publish(): the caller has it at the end of its search.

SourceFiles
    lineCellGroup.C

\*---------------------------------------------------------------------------*/

#ifndef lineCellGroup_H
#define lineCellGroup_H

#include "fvMesh.H"
#include "UPstreamWindow.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class lineCellGroup
{
public:

    //- One face of a cell
    struct face
    {
        vector S;       // area vector out of the cell
        point c;        // centre
        label rank;     // the rank and its cell behind the face; rank -1: a
        label cell;     // patch that is no processor patch
    };

    //- A minimum of |P| > 0 inside its cell: the point and the eigenvectors
    struct sink { point x; tensor e; };

    //- The cells of one rank of the group
    struct cells
    {
        label at = -1;              // index of the rank in the group
        label nCells = 0;
        const scalar* psi = nullptr;
        const point* C = nullptr;
        const vector* g = nullptr;          // the quadratic of psi
        const symmTensor* H = nullptr;
        const label* order = nullptr;
        const scalar* size = nullptr;
        const label* sinkOf = nullptr;      // cell to sink, -1: none
        const sink* sinks = nullptr;
        const label* first = nullptr;       // faces first[k] to first[k+1]
        const face* faces = nullptr;
        const label* starts = nullptr;      // the cells that ask for a line
    };


private:

    //- At the start of the data of every rank
    struct header { label nCells; label nFaces; label nStarts; alignas(64) label next; };

    const fvMesh& mesh_;

    //- Communicator of the group, -1: this rank alone
    label comm_;

    //- World rank to index in the group (-1: outside), and back
    labelList indexOf_;
    labelList rankOf_;
    label me_;

    //- The storage: shared, or local
    UPstream::Window window_;
    List<scalar> local_;
    char* own_;
    std::streamsize capacity_;

    List<cells> cells_;
    label nFaces_;

    //- Cells that take() gives at once
    static constexpr label chunk_ = 32;

    //- Bytes of the data of a rank; sets the pointers of c if base is given
    static std::streamsize layout(char* base, const label nCells, const label nFaces, cells& c);

    char* data(const label r) const;

    void close();

    lineCellGroup(const lineCellGroup&) = delete;
    void operator=(const lineCellGroup&) = delete;


public:

    //- machine: all ranks of this machine, otherwise this rank alone
    lineCellGroup(const fvMesh& mesh, const bool machine);

    ~lineCellGroup();

    //- Ranks in the group, and the index of this one
    label size() const { return cells_.size(); }
    label me() const { return me_; }

    //- Index in the group of a world rank, -1: outside; and back
    label indexOf(const label rank) const { return indexOf_[rank]; }
    label rankOf(const label r) const { return rankOf_[r]; }

    const cells& operator[](const label r) const { return cells_[r]; }
    const cells& own() const { return cells_[me_]; }

    void setMesh();

    void publish
    (
        const UList<scalar>& psi,
        const UList<vector>& g,
        const UList<symmTensor>& H,
        const UList<label>& order,
        const UList<scalar>& size
    );

    void publishSinks(const UList<label>& sinkOf, const UList<sink>& sinks);

    void start(const labelUList& cells);

    //- Some cells of the rank r that nobody has taken: starts[begin] to
    //  starts[end-1]. False: none left
    bool take(const label r, label& begin, label& end) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
