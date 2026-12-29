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

\*---------------------------------------------------------------------------*/

#include "lineCellGroup.H"
#include "processorPolyPatch.H"
#include "Pstream.H"
#include "PstreamReduceOps.H"

#include <atomic>
#include <cstring>

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

std::streamsize Foam::lineCellGroup::layout
(
    char* base,
    const label nCells,
    const label nFaces,
    cells& c
)
{
    std::streamsize at = 0;
    auto place = [&](auto*& p, const std::streamsize n)
    {
        typedef std::remove_reference_t<decltype(*p)> T;
        if (base) { p = reinterpret_cast<T*>(base + at); }
        at += (n*std::streamsize(sizeof(T)) + 63)/64*64;
    };
    const header* h = nullptr;
    place(h, 1);
    c.nCells = nCells;
    place(c.psi, nCells); place(c.C, nCells); place(c.g, nCells);
    place(c.H, nCells); place(c.order, nCells); place(c.size, nCells);
    place(c.sinkOf, nCells); place(c.first, nCells + 1);
    place(c.faces, nFaces); place(c.starts, nCells);
    place(c.sinks, nCells);
    return at;
}


char* Foam::lineCellGroup::data(const label r) const
{
    return (comm_ < 0 || r == me_) ? own_ : window_.view_shared<char>(r).data();
}


void Foam::lineCellGroup::close()
{
    if (window_.good())
    {
        window_.unlock_all();
        window_.close();
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::lineCellGroup::lineCellGroup(const fvMesh& mesh, const bool machine)
:
    mesh_(mesh),
    comm_(-1),
    indexOf_(UPstream::nProcs(), -1),
    rankOf_(1, UPstream::myProcNo()),
    me_(0),
    window_(),
    local_(),
    own_(nullptr),
    capacity_(0),
    cells_(),
    nFaces_(-1)
{
    if (machine && UPstream::parRun() && UPstream::hasNodeCommunicators())
    {
        comm_ = UPstream::commLocalNode();
        rankOf_ = UPstream::procID(comm_);
        me_ = UPstream::myProcNo(comm_);
    }
    forAll(rankOf_, r) { indexOf_[rankOf_[r]] = r; }
    cells_.resize(rankOf_.size());
}


Foam::lineCellGroup::~lineCellGroup()
{
    close();
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::lineCellGroup::setMesh()
{
    const vectorField& C = mesh_.cellCentres();
    const cellList& cellFaces = mesh_.cells();
    const label nC = C.size();
    label nF = 0;
    for (const cell& c : cellFaces) { nF += c.size(); }
    const cells& old = cells_[me_];
    // every rank, not the group only: a face knows the cell behind it by its
    // number on the other rank
    if
    (
        returnReduceAnd
        (
            nFaces_ == nF && old.nCells == nC
         && (nC == 0 || !std::memcmp(old.C, C.cdata(), C.size_bytes()))
        )
    )
    {
        return;
    }
    nFaces_ = nF;

    cells mine;
    const std::streamsize need = layout(nullptr, nC, nF, mine);
    if (comm_ < 0)
    {
        if (need > capacity_)
        {
            capacity_ = need + need/4;
            local_.resize_nocopy(capacity_/sizeof(scalar) + 9);
            // on a cache line, as in the shared memory
            const auto p = reinterpret_cast<std::uintptr_t>(local_.data());
            own_ = local_.data_bytes() + (64 - p%64)%64;
        }
    }
    else if (returnReduceOr(need > capacity_, comm_))
    {
        close();
        capacity_ = (need + need/4)/4096*4096 + 4096;
        own_ = window_.allocate_shared<char>(capacity_, comm_).data();
        window_.lock_all();
    }
    layout(own_, nC, nF, mine);
    mine.at = me_;
    cells_[me_] = mine;
    header& h = *new (own_) header;
    h.nCells = nC; h.nFaces = nF; h.nStarts = 0; h.next = 0;
    std::memcpy(const_cast<point*>(mine.C), C.cdata(), C.size_bytes());

    // the cells behind the processor faces, in the order of the patch faces
    const polyBoundaryMesh& pbm = mesh_.boundaryMesh();
    labelListList send(UPstream::nProcs()), recv;
    for (const polyPatch& pp : pbm)
    {
        if (pp.type() != processorPolyPatch::typeName) { continue; }
        send[refCast<const processorPolyPatch>(pp).neighbProcNo()] = pp.faceCells();
    }
    Pstream::exchange<labelList, label>(send, recv);

    const vectorField& Cf = mesh_.faceCentres();
    const vectorField& Sf = mesh_.faceAreas();
    const labelList& own = mesh_.faceOwner();
    const labelList& nei = mesh_.faceNeighbour();
    label* first = const_cast<label*>(mine.first);
    face* faces = const_cast<face*>(mine.faces);
    label n = 0;
    forAll(cellFaces, k)
    {
        first[k] = n;
        for (const label f : cellFaces[k])
        {
            face& q = faces[n++];
            q.S = (own[f] == k ? 1 : -1)*Sf[f];
            q.c = Cf[f];
            q.rank = -1; q.cell = -1;
            if (f < nei.size())
            {
                q.rank = UPstream::myProcNo();
                q.cell = (own[f] == k ? nei[f] : own[f]);
                continue;
            }
            const polyPatch& pp = pbm[pbm.whichPatch(f)];
            if (pp.type() == processorPolyPatch::typeName)
            {
                q.rank = refCast<const processorPolyPatch>(pp).neighbProcNo();
                q.cell = recv[q.rank][f - pp.start()];
            }
        }
    }
    first[nC] = n;
}


void Foam::lineCellGroup::publish
(
    const UList<scalar>& psi,
    const UList<vector>& g,
    const UList<symmTensor>& H,
    const UList<label>& order,
    const UList<scalar>& size
)
{
    const cells& c = cells_[me_];
    if (!c.nCells) { return; }
    std::memcpy(const_cast<scalar*>(c.psi), psi.cdata(), c.nCells*sizeof(scalar));
    std::memcpy(static_cast<void*>(const_cast<vector*>(c.g)), g.cdata(), c.nCells*sizeof(vector));
    std::memcpy(static_cast<void*>(const_cast<symmTensor*>(c.H)), H.cdata(), c.nCells*sizeof(symmTensor));
    std::memcpy(const_cast<label*>(c.order), order.cdata(), c.nCells*sizeof(label));
    std::memcpy(const_cast<scalar*>(c.size), size.cdata(), c.nCells*sizeof(scalar));
}


void Foam::lineCellGroup::publishSinks
(
    const UList<label>& sinkOf,
    const UList<sink>& sinks
)
{
    const cells& c = cells_[me_];
    if (!c.nCells) { return; }
    std::memcpy(const_cast<label*>(c.sinkOf), sinkOf.cdata(), c.nCells*sizeof(label));
    std::copy(sinks.cbegin(), sinks.cend(), const_cast<sink*>(c.sinks));
}


void Foam::lineCellGroup::start(const labelUList& cells)
{
    header& h = *reinterpret_cast<header*>(own_);
    std::copy(cells.cbegin(), cells.cend(), const_cast<label*>(cells_[me_].starts));
    h.nStarts = cells.size();
    h.next = 0;
    if (comm_ < 0) { return; }

    std::atomic_thread_fence(std::memory_order_seq_cst);
    window_.sync();
    UPstream::barrier(comm_);
    window_.sync();
    forAll(cells_, r)
    {
        if (r == me_) { continue; }
        char* p = data(r);
        const header& q = *reinterpret_cast<const header*>(p);
        layout(p, q.nCells, q.nFaces, cells_[r]);
        cells_[r].at = r;
    }
}


bool Foam::lineCellGroup::take(const label r, label& begin, label& end) const
{
    header& h = *reinterpret_cast<header*>(data(r));
    begin = __atomic_fetch_add(&h.next, chunk_, __ATOMIC_RELAXED);
    end = min(begin + chunk_, h.nStarts);
    return begin < h.nStarts;
}

// ************************************************************************* //
