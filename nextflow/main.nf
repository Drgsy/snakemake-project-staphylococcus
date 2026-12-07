nextflow.enable.types = true

// Potok Nextflow: ten sam przebieg co workflow/Snakefile.
// Parametry są w nextflow.config (blok params) i można je nadpisać
// przy uruchomieniu, np.: nextflow run nextflow/main.nf --genomesDir genomes_all --qcovs 95
//
// Skrypty z bin/ (nextflow/bin to symlink do wspólnego ../bin) Nextflow sam dodaje do PATH, dlatego wywołujemy je bez ścieżki.

// Jedno zadanie na genom: wszystkie 7 zapytań naraz (w Snakemake: genom × gen),
// dlatego nie ma tu odpowiednika reguły merge_flt.
// BLAST z conda (domyślnie) albo z obrazu apptainera (-profile apptainer), tak jak w Snakefile.
process blastn {
    conda     params.apptainer ? null : "${projectDir}/../envs/powb-blast.yml"
    container params.apptainer ? params.blastSif : null

    input:
        cols: String
        evalue: Float
        queries: List<Path>
        record( asmid: String, subj: Path )

    output:
        record( asmid: asmid, blout: file("blastn_${asmid}.tsv") )

    script:
        """
        cat ${queries.join(' ')} > queries.fna
        gunzip -c ${subj} | blastn -evalue ${evalue} -outfmt "6 ${cols}" -query queries.fna -subject - -out blastn_${asmid}.tsv
        """
}

process filtres {
    conda "${projectDir}/../envs/powb-python.yml"

    input:
        cols: String
        qcovs: Integer
        record( asmid: String, blout: Path )

    output:
        record( asmid: asmid, alleles: file("filtered_${asmid}.tsv") )

    script:
        """
        filter.py --eqlen --asmid ${asmid} --qcovs ${qcovs} --cols "${cols}" --input ${blout} --output filtered_${asmid}.tsv
        """
}

process mlstn {
    conda "${projectDir}/../envs/powb-python.yml"

    input:
        allelesdb: Path
        mlstdb: Path
        record( asmid: String, alleles: Path )

    output:
        file("mlst_${asmid}.tsv")

    script:
        """
        mlst.py --asmid ${asmid} --allelesdb ${allelesdb} --mlstdb ${mlstdb} --alleles ${alleles} --output mlst_${asmid}.tsv
        """
}

process merge_mlst {
    input:
        paths: List<Path>

    output:
        file('merged_mlst.tsv')

    exec:
        // collect() oddaje pliki w kolejności kończenia zadań, więc sortujemy po nazwie (= po asmid),
        // żeby tabela, a przez to i drzewo NJ, były zawsze takie same (i takie jak w Snakemake)
        def sorted = paths.sort(false) { p -> p.name }
        def merged = task.workDir.resolve('merged_mlst.tsv')
        merged << sorted.first().readLines().first() + '\n'
        sorted.each { path ->
            def lines = path.readLines()
            if ( lines.size() > 1 ) {
                merged << lines.tail().join('\n') + '\n'
            }
        }
}

process unique_st {
    conda "${projectDir}/../envs/powb-python.yml"

    input:
        mlst: Path

    output:
        file('unique_mlst.fna')

    script:
        """
        unique.py --input ${mlst} --output unique_mlst.fna
        """
}

process tree {
    conda "${projectDir}/../envs/powb-python.yml"

    input:
        mlst: Path
        seqs: Path

    output:
        record( tree: file('tree.nwk'), vis: file('tree.png') )

    script:
        """
        tree.py --mlst ${mlst} --seqs ${seqs} --outtree tree.nwk --outvis tree.png
        """
}

workflow {
    main:
        def cols = 'qseqid qlen sseqid length qcovs pident evalue sseq'

        col_ch = channel.value(cols)
        ev_ch  = channel.value(params.evalue as Float)
        cov_ch = channel.value(params.qcovs as Integer)
        q_ch   = channel.value(files(params.queriesDir + '/*.fna', checkIfExists: true))
        s_ch   = channel.fromPath(params.genomesDir + '/*.fna.gz', checkIfExists: true)

        asm_s_ch = s_ch.map { path ->
            def asmid = (path.name =~ /(.+)\.fna/)[0][1]
            record( asmid: asmid, subj: path )
        }

        // Genomy bez trafień BLAST też idą dalej (filter.py obsługuje pusty plik),
        // więc w tabeli wynikowej dostają ST = -1 tak jak w wersji Snakemake.
        blout_ch = blastn(col_ch, ev_ch, q_ch, asm_s_ch)
        fout_ch  = filtres(col_ch, cov_ch, blout_ch)

        adb_ch   = channel.value(file(params.allelesdb, checkIfExists: true))
        mdb_ch   = channel.value(file(params.mlstdb, checkIfExists: true))
        mlst_ch  = mlstn(adb_ch, mdb_ch, fout_ch)

        mmlst_ch = merge_mlst( mlst_ch.collect().map { it -> it.toList() } )
        uniq_ch  = unique_st(mmlst_ch)
        tree_ch  = tree(mmlst_ch, uniq_ch)

    publish:
        merged_mlst = mmlst_ch
        unique_seqs = uniq_ch
        tree_files  = tree_ch.map { rec -> [rec.tree, rec.vis] }
}

output {
    merged_mlst {
        path "merge_mlst"
    }
    unique_seqs {
        path "unique"
    }
    tree_files {
        path "tree"
    }
}
