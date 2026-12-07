#!/usr/bin/env python3
"""inv-wisps: key ringLinearConvex (default false) in ringLinearNormal.[HC] of the clone."""
import sys
root = sys.argv[1]
H = root + '/src/davof/normalModels/ringLinearNormal.H'
C = root + '/src/davof/normalModels/ringLinearNormal.C'

def sub(path, old, new):
    s = open(path).read()
    if s.count(old) != 1:
        sys.exit('patch: %s: %d matches for %r' % (path, s.count(old), old[:60]))
    open(path, 'w').write(s.replace(old, new))

sub(H, """        bool commReuse_;
""", """        bool commReuse_;

        //- ringLinearConvex (default false): the weights 1/W - (q_j - qbar).y
        //  of the fit are clipped at zero, so that the normal is a
        //  non-negative combination of the ring's area vectors g_j m_j and
        //  stays in their cone (no extrapolation beyond the ring; inv-wisps
        //  2026-12-07)
        bool convex_;
""")
sub(H, """        ringLinearDiag         false;  // print only, per pass
""", """        ringLinearDiag         false;  // print only, per pass
        ringLinearConvex       false;  // weights clipped at zero
""")
sub(C, """    commReuse_(dict.getOrDefault<Switch>("ringLinearCommPatternReuse", Switch(false))),
""", """    commReuse_(dict.getOrDefault<Switch>("ringLinearCommPatternReuse", Switch(false))),
    convex_(dict.getOrDefault<Switch>("ringLinearConvex", Switch(false))),
""")
sub(C, """    if (fewSyncs_)
    {
        Info<< "davof: ringLinear reductions of the fit deferred to the end of the reconstruction" << endl;
    }
}
""", """    if (fewSyncs_)
    {
        Info<< "davof: ringLinear reductions of the fit deferred to the end of the reconstruction" << endl;
    }

    if (convex_)
    {
        Info<< "davof: ringLinear convex on (negative weights of the fit clipped at zero)" << endl;
    }
}
""")
sub(C, """            const scalar wgt = 1.0/W - wy;
            a += ms[j]*wgt;
            if (wgt < 0) neg = true;
""", """            scalar wgt = 1.0/W - wy;
            if (wgt < 0) neg = true;
            if (convex_ && wgt < 0) wgt = 0;
            a += ms[j]*wgt;
""")
print('patched')
