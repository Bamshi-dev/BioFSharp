namespace BioFSharp.IO

open BioFSharp.FileFormats.PDB
open System.IO

module PDB =

    module ActivePatterns =
        
        /// Parses a number or returns the default value if the field is empty or missing
        let private floatOrDefault (defaultValue: float) (field: string) =
            if field.Trim() = "" then defaultValue else float field
            
        /// Powers of ten that are exact as floats
        let private powersOfTen = Array.init 16 (fun k -> pown 10.0 k)

        /// Reads a number of the form [-]digits[.digits] with at most 15 digits from the columns first to last (zero-based, inclusive) without copying them.
        /// Returns the sign, the digits as one integer, and the number of decimals (-1 without decimal point), or ValueNone for empty fields and other forms.
        let private tryDecimal (line: string) (first: int) (last: int) =
            let last = min last (line.Length - 1)
            let mutable i = first
            while i <= last && line.[i] = ' ' do i <- i + 1
            let negative = i <= last && line.[i] = '-'
            if negative then i <- i + 1
            let mutable digits = 0L
            let mutable count = 0
            let mutable decimals = -1
            let mutable valid = true
            while valid && i <= last && line.[i] <> ' ' do
                let c = line.[i]
                if c >= '0' && c <= '9' then
                    digits <- digits * 10L + int64 c - int64 '0'
                    count <- count + 1
                    if decimals >= 0 then decimals <- decimals + 1
                elif c = '.' && decimals < 0 then
                    decimals <- 0
                else
                    valid <- false
                i <- i + 1
            while i <= last && line.[i] = ' ' do i <- i + 1
            if valid && i > last && count > 0 && count <= 15 then ValueSome struct (negative, digits, decimals)
            else ValueNone

        /// Parses the integer in the columns first to last (zero-based, inclusive)
        let private readInt (line: string) (first: int) (last: int) =
            match tryDecimal line first last with
            | ValueSome struct (negative, digits, -1) when digits <= int64 System.Int32.MaxValue ->
                if negative then -(int digits) else int digits
            | _ -> line.[first..last].Trim() |> int

        /// Parses the number in the columns first to last (zero-based, inclusive), or returns ValueNone for empty fields and other forms.
        /// Digits divided by an exact power of ten give the same float as parsing the text.
        let private tryFloat (line: string) (first: int) (last: int) =
            match tryDecimal line first last with
            | ValueSome struct (negative, digits, decimals) ->
                let value = float digits / powersOfTen.[max decimals 0]
                ValueSome (if negative then -value else value)
            | ValueNone -> ValueNone

        /// Parses the number in the columns first to last (zero-based, inclusive)
        let private readFloat (line: string) (first: int) (last: int) =
            match tryFloat line first last with
            | ValueSome value -> value
            | ValueNone -> line.[first..last].Trim() |> float

        /// Parses the number in the columns first to last (zero-based, inclusive), or returns the default value if the field is empty or missing
        let private readFloatOrDefault (defaultValue: float) (line: string) (first: int) (last: int) =
            match tryFloat line first last with
            | ValueSome value -> value
            | ValueNone -> line.[first..last] |> floatOrDefault defaultValue
                /// Recently read texts. Equal texts share one string, and the fixed size keeps the memory bounded.
                /// 
        let private texts : string [] = Array.zeroCreate 4096

        /// Returns the text of the columns first to last (zero-based, inclusive), or the equal string read before
        let private shared (line: string) (first: int) (last: int) =
            let last = min last (line.Length - 1)
            let length = last - first + 1
            if length <= 0 then ""
            else
                let mutable hash = length
                for i in first .. last do hash <- hash * 31 + int line.[i]
                let slot = hash &&& (texts.Length - 1)
                let text = texts.[slot]
                if not (isNull text) && text.Length = length && System.String.CompareOrdinal(text, 0, line, first, length) = 0 then text
                else
                    let text = line.Substring(first, length)
                    texts.[slot] <- text
                    text

        /// Reads the text of the columns first to last (zero-based, inclusive) without surrounding whitespace
        let private readText (line: string) (first: int) (last: int) =
            let mutable first = first
            let mutable last = min last (line.Length - 1)
            while first <= last && System.Char.IsWhiteSpace line.[first] do first <- first + 1
            while last >= first && System.Char.IsWhiteSpace line.[last] do last <- last - 1
            shared line first last

        /// Recently read atom names. Equal names share one instance, and the fixed size keeps the memory bounded.
        let private atomNames : AtomName [] = Array.zeroCreate 4096

        /// Reads the atom name of columns 13 - 16, or the equal atom name read before
        let private readAtomName (line: string) : AtomName =
            let chemicalSymbol      = shared line 12 13
            let remotenessIndicator = shared line 14 14
            let branchDesignator    = shared line 15 15
            let hash = (chemicalSymbol.GetHashCode() * 31 + remotenessIndicator.GetHashCode()) * 31 + branchDesignator.GetHashCode()
            let slot = hash &&& (atomNames.Length - 1)
            let name = atomNames.[slot]
            if not (isNull (box name)) && name.ChemicalSymbol = chemicalSymbol && name.RemotenessIndicator = remotenessIndicator && name.BranchDesignator = branchDesignator then name
            else
                let name = { ChemicalSymbol = chemicalSymbol; RemotenessIndicator = remotenessIndicator; BranchDesignator = branchDesignator }
                atomNames.[slot] <- name
                name
                
        let (|ATOM|_|) (line:string) = 
            if line.StartsWith "ATOM" then
                let serialNumber                = readInt                 line 6 10
                let name                        = readAtomName            line
                let alternateLocationIndicator  = readText                line 16 16
                let residueName                 = readText                line 17 19
                let chainIdentifier             = readText                line 21 21
                let residueSequenceNumber       = readInt                 line 22 25
                let residueInsertionCode        = readText                line 26 26
                let x                           = readFloat               line 30 37
                let y                           = readFloat               line 38 45
                let z                           = readFloat               line 46 53
                let occupancy                   = readFloatOrDefault 1.0  line 54 59
                let temperatureFactor           = readFloatOrDefault 0.0  line 60 65
                let segmentIdentifier           = readText                line 72 75
                let elementSymbol               = readText                line 76 77
                let charge                      = readText                line 78 79
                Some (
                    Atom.create(
                        serialNumber              ,
                        name                      ,
                        alternateLocationIndicator,
                        residueName               ,
                        chainIdentifier           ,
                        residueSequenceNumber     ,
                        residueInsertionCode      ,
                        x                         ,
                        y                         ,
                        z                         ,
                        occupancy                 ,
                        temperatureFactor         ,
                        segmentIdentifier         ,
                        elementSymbol             ,
                        charge
                    )
                )
            else
                None

        let (|HETATM|_|) (line:string) = 
            if line.StartsWith "HETATM" then
                let serialNumber                = readInt                 line 6 10
                let name                        = readAtomName            line
                let alternateLocationIndicator  = readText                line 16 16
                let residueName                 = readText                line 17 19
                let chainIdentifier             = readText                line 21 21
                let residueSequenceNumber       = readInt                 line 22 25
                let residueInsertionCode        = readText                line 26 26
                let x                           = readFloat               line 30 37
                let y                           = readFloat               line 38 45
                let z                           = readFloat               line 46 53
                let occupancy                   = readFloatOrDefault 1.0  line 54 59
                let temperatureFactor           = readFloatOrDefault 0.0  line 60 65
                let segmentIdentifier           = readText                line 72 75
                let elementSymbol               = readText                line 76 77
                let charge                      = readText                line 78 79
                Some (
                    HetAtom.create(
                        serialNumber              ,
                        name                      ,
                        alternateLocationIndicator,
                        residueName               ,
                        chainIdentifier           ,
                        residueSequenceNumber     ,
                        residueInsertionCode      ,
                        x                         ,
                        y                         ,
                        z                         ,
                        occupancy                 ,
                        temperatureFactor         ,
                        segmentIdentifier         ,
                        elementSymbol             ,
                        charge
                    )
                )
            else
                None

        let (|TER|_|) (line:string) = 
        
            let emptyToOpt (str: string) =
                if str.Trim().Length = 0 then None else Some str

            if line.StartsWith "TER" then
                let serialNumber            = line.[6..10]  |> emptyToOpt |> Option.map int
                let residueName             = line.[17..19].Trim() |> emptyToOpt 
                let chainIdentifier         = line.[21..21] |> emptyToOpt 
                let residueSequenceNumber   = line.[22..25] |> emptyToOpt |> Option.map int
                let residueInsertionCode    = line.[26..26] |> emptyToOpt 

                Some (
                    Terminator.create(
                        ?SerialNumber         = serialNumber         ,
                        ?ResidueName          = residueName          ,
                        ?ChainIdentifier      = chainIdentifier      ,
                        ?ResidueSequenceNumber= residueSequenceNumber,
                        ?ResidueInsertionCode = residueInsertionCode 
                    )
                )
            else
                None

        
        let (|DBREF|_|) (line:string) = 
            let emptyToOpt (str: string) =
                if str.Trim().Length = 0 then None else Some str

            if line.StartsWith "DBREF " then
                let idCode          = line[7..10].Trim()
                let chainIdentifier = line[12] |> string
                let seqBegin        = line[14..17].Trim() |> int
                let insertBegin     = line[18] |> string |> emptyToOpt 
                let seqEnd          = line[20..23].Trim() |> int
                let insertEnd       = line[24] |> string |> emptyToOpt 
                let database        = line[26..31].Trim()
                let dbAccession     = line[33..40].Trim()
                let dbIdCode        = line[42..54].Trim()
                let dbSeqBegin      = line[55..59].Trim() |> int
                let iDBnsBeg        = line[60] |> string |> emptyToOpt 
                let dbSeqEnd        = line[62..66].Trim() |> int
                let dbInsEnd        = line[67] |> string |> emptyToOpt 

                Some (
                    DBREF.create(
                        idCode          = idCode,
                        chainIdentifier = chainIdentifier,
                        seqBegin        = seqBegin,
                        seqEnd          = seqEnd,
                        database        = database,
                        dbAccession     = dbAccession,
                        dbIdCode        = dbIdCode,
                        dbSeqBegin      = dbSeqBegin,
                        dbSeqEnd        = dbSeqEnd,
                        ?insertBegin    = insertBegin,
                        ?insertEnd      = insertEnd,
                        ?iDBnsBeg       = iDBnsBeg,
                        ?dbInsEnd       = dbInsEnd
                    )       
                )
            else
                None
        let (|MODEL|_|) (line:string) =
            if line.StartsWith "MODEL" then
                Some (line.[6..].Trim() |> int)
            else
                None

        let (|ENDMDL|_|) (line:string) =
            if line.StartsWith "ENDMDL" then
                Some ()
            else
                None                

    let tryParseCoordinateLine (line:string) =
        match line with
        | ActivePatterns.ATOM      a -> Some (Coordinate.Atom a)
        | ActivePatterns.HETATM    h -> Some (Coordinate.HetAtom h)
        | ActivePatterns.TER       t -> Some (Coordinate.Terminator t)
        | ActivePatterns.MODEL     m -> Some (Coordinate.Model m)
        | ActivePatterns.ENDMDL      -> Some Coordinate.EndModel        
        | _ -> None

    let readDBREFs (path: string) =
        path
        |> File.ReadAllLines 
        |> Seq.choose (fun x -> match x with | ActivePatterns.DBREF d -> Some d | _ -> None)

    let readCoordinates (path: string) =
        path
        |> File.ReadAllLines 
        |> Seq.choose tryParseCoordinateLine