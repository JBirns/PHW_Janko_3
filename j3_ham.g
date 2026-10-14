### Looking for Hamilton path in valency-2040 orbital graph of J3 / L2(16).2:

### Load Packages 
if LoadPackage("atlasrep") = fail then
    Error("The AtlasRep package is required.");
fi;

if LoadPackage("digraphs") = fail then
    Error("The Digraphs package is required.");
fi;


### Get (degree 6156) primitive permutation rep data

repInfo := OneAtlasGeneratingSetInfo(
    "J3",
    IsPermGroup, true,
    NrMovedPoints, 6156
);;

if repInfo = fail then
    Error("Could not find the degree-6156 permutation representation of J3.");
fi;

grp := AtlasGroup(repInfo);;

if NrMovedPoints(grp) <> 6156 then
    Error("Expected the degree-6156 representation of J3.");
fi;

points := [1..6156];
basept := 1;

stab := Stabilizer(grp, basept);

Print("Loaded J3 of degree ", NrMovedPoints(grp), ".\n");
Print("|G| = ", Size(grp), "\n");
Print("|G_basept| = ", Size(stab), "\n\n");



### Suborbit data

suborbs := Orbits(stab, points);

Print("Subdegrees: ", List(suborbs, Length), "\n");

positions2040 := PositionsProperty(
    suborbs,
    x -> Length(x) = 2040
);

if Length(positions2040) <> 1 then
    Error("Expected a unique suborbit of length 2040.");
fi;

targetSuborb := suborbs[positions2040[1]];



### Construct obrit graph and verify basic information
#
# targetSuborb is the neighbourhood of basept.
# For each vertex v choose an element sending basept to v and transport
# targetSuborb by that element.

adjList := [];

Print("Constructing orbital graph...\n");

for vertex in points do

    moveElt := RepresentativeAction(
        grp,
        basept,
        vertex,
        OnPoints
    );

    if moveElt = fail then
        Error("RepresentativeAction failed.");
    fi;

    adjList[vertex] :=
        Set(List(targetSuborb, x -> x ^ moveElt));

    if vertex mod 500 = 0 then
        Print("  completed vertex ", vertex, " / 6156\n");
    fi;

od;

Print("Orbital graph constructed.\n\n");

dig := Digraph(adjList);

Print(
    "Number of vertices: ",
    DigraphNrVertices(dig),
    "\n"
);

Print(
    "Number of directed edges: ",
    DigraphNrEdges(dig),
    "\n"
);

Print(
    "Strongly connected: ",
    IsStronglyConnectedDigraph(dig),
    "\n\n"
);


### Search

Print("Searching for a Hamilton path...\n");

hamPath := HamiltonianPath(dig);


### Report Findings

if hamPath = fail then

    Print("\nNo Hamilton path/cycle found.\n");

else

    Print("\nHAMILTONIAN OBJECT FOUND.\n\n");

    Print(
        "Length of returned list: ",
        Length(hamPath),
        "\n"
    );

    Print(
        "First and last entries: ",
        hamPath[1],
        " and ",
        hamPath[Length(hamPath)],
        "\n\n"
    );

    
    ### Case 1: GAP has returned a Hamilton cycle in closed form

    if Length(hamPath) = 6157
       and hamPath[1] = hamPath[6157] then

        cyclePath := hamPath{[1..6156]};

        verifiedCycle :=
            Length(Set(cyclePath)) = 6156
            and ForAll(
                [1..6155],
                i -> cyclePath[i+1] in adjList[cyclePath[i]]
            )
            and cyclePath[1] in adjList[cyclePath[6156]];

        Print("Closed Hamilton cycle detected.\n");
        Print("Hamilton cycle verification: ",
              verifiedCycle, "\n\n");

        
        ### Delete the closing edge to make cyclePath a Hamilton path:

        verifiedPath :=
            Length(cyclePath) = 6156
            and Length(Set(cyclePath)) = 6156
            and ForAll(
                [1..6155],
                i -> cyclePath[i+1] in adjList[cyclePath[i]]
            );

        Print("After deleting the closing edge:\n");
        Print("Hamilton path verification: ",
              verifiedPath, "\n");
        Print(
            "Path endpoints: ",
            cyclePath[1], " and ",
            cyclePath[6156], "\n"
        );
        Print("Number of vertices: 6156\n");
        Print("Number of edges: 6155\n\n");

        if verifiedPath then
            Print("VERIFIED MONOCHROMATIC HAMILTON PATH FOUND.\n");
        fi;


    ### Case 2: an ordinary Hamilton path was returned

    elif Length(hamPath) = 6156 then

        verifiedPath :=
            Length(Set(hamPath)) = 6156
            and ForAll(
                [1..6155],
                i -> hamPath[i+1] in adjList[hamPath[i]]
            );

        Print("Hamilton path verification: ",
              verifiedPath, "\n");

    else

        Print("Unexpected output format.\n");

    fi;

fi;
