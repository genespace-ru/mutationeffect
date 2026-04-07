package ru.biosoft.mutationeffect.calculators.test;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;

import javax.sound.midi.Sequence;

import ru.biosoft.bsa.LinearSequence;
import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.Fasta;
import ru.biosoft.mutationeffect.data.Genome;
import ru.biosoft.mutationeffect.data.Interval;
import ru.biosoft.mutationeffect.data.gene.Genes;
import ru.biosoft.mutationeffect.data.gene.Transcript;

public class Test1 {
	public static void main(String[] args) throws Exception {
		AppContext context = AppContext.testContext();
		
		Genome genome = Data.getData(Genome.class, context);
		
		Genes genes = Data.getData(Genes.class, context );
		
		String gene = "TP53";
		List<Transcript> transcriptList = genes.byGeneId.get(gene).transcripts;
		context.getLogger().info("Found " + transcriptList.size() + " transcripts for gene " + gene);
		
		List<Transcript> codingTranscripts = new ArrayList<>();
		for(Transcript t : transcriptList)
			if(t.isCoding())
				codingTranscripts.add(t);
		context.getLogger().info("Found " + codingTranscripts.size() + " coding transcripts");
		
		Comparator<Transcript> cmp =  Comparator.comparing(t->t.getCodingLength());
		Collections.sort(codingTranscripts, cmp.reversed());
		for(Transcript t : codingTranscripts)
			context.getLogger().info("Transcript " + t.getName() + " coding length=" + t.getCodingLength() );
		
		context.getLogger().info("Using transcrpt with longest coding length");
		Transcript transcript = codingTranscripts.get(0);
		
		int codingLength = transcript.getCodingLength();
		int proteinLength = codingLength/3;
		double percentRemoved = 15;
		int aminoAcidsRemoved = (int) Math.ceil( proteinLength * percentRemoved / 100.0);//round to the upper integer to remove at least @percentRemoved
		int newProteinLength = proteinLength - aminoAcidsRemoved;
		int cDNAStopPos = newProteinLength*3;
		
		for(String stopCodon : new String[] {"TGA", "TAG", "TAA"})
		{
			System.out.println("To make protein " + newProteinLength + "aa long with new stop " + stopCodon );
			List<Variant> mutations = mutateCDS(transcript, cDNAStopPos, stopCodon.getBytes(), genome);
			for(Variant v : mutations)
				System.out.println(v.toJSON());
		}
		
		
	}
	
	public static List<Variant> mutateCDS(Transcript t, int cDNAPos, byte[] altSeq, Genome genome)
	{
		List<Variant> result = new ArrayList<>();
		byte[] chrSeq = genome.chromosomes.get(t.getChromosome());
		int id = 1;
		for(int i = 0; i < altSeq.length; i++)
		{
			int genomicPosition = t.getCodingCoordSystem().translateCoordinateBack(cDNAPos+i);
			byte refOnGenome = chrSeq[genomicPosition];
			byte altOnCDNA = altSeq[i];
			byte altOnGenome = t.isOnPositiveStrand() ? altOnCDNA : Fasta.comp(altOnCDNA);
			if(refOnGenome != altOnGenome)
			{
				Variant var = new Variant();
				var.chr = t.getChromosome();
				var.pos = genomicPosition;
				var.ref = new String(new byte[] {refOnGenome});
				var.alt = new String(new byte[] {altOnGenome});
				var.autoId = id++;
				var.id = String.valueOf(var.autoId);
				result.add(var);
			}
		}
		return result;
	}
	
	/*
	public static Variant mergeVariants(List<Variant> vs, Genome genome)
	{
		if(vs.isEmpty())
			throw new IllegalArgumentException();
		int xMin = Integer.MAX_VALUE;
		int xMax = Integer.MIN_VALUE;
		String chrName = null;
		for(Variant v : vs)
		{
			if(chrName == null)
				chrName = v.chr;
			else if(!chrName.equals(v.chr))
				throw new IllegalArgumentException();
			if(v.pos < xMin)
				xMin = v.pos;
			else if(v.pos > xMax)
				xMax = v.pos;
		}
		byte[] chrSeq = genome.chromosomes.get(chrName);
		byte[] refseq = Arrays.copyOfRange(chrSeq, xMin, xMax+1);
		byte[] altChrSeq = applyVariants(chrSeq, vs);
	}
	*/
	
	public static byte[] applyVariants(byte[] refseq, List<Variant> vs)
	{
		Comparator<Variant> cmp = Comparator.comparing(v->v.pos);
		Collections.sort(vs,cmp);
        int lengthDiff = 0;
        for( Variant v : vs )
            lengthDiff += v.alt.length() - v.ref.length();

        byte[] altBytes = new byte[refseq.length + lengthDiff];

        int refPos = 0;
        int altPos = 0;
        for( Variant v : vs )
        {
            while( refPos < v.pos )
            {
                altBytes[altPos++] = refseq[ refPos++ ];
            }
            for( byte element : v.alt.getBytes() )
                altBytes[altPos++] = element;
            
            for( byte ref : v.ref.getBytes())
            {
                char fromVariation = (char)Character.toLowerCase( ref );
                char fromGenome = (char)Character.toLowerCase( refseq[ refPos++ ] );
                if(fromVariation != fromGenome)
                    throw new IllegalArgumentException("Variation (" + v.id + ") is not matched to reference sequence: " + fromVariation + " != " + fromGenome + "."
                            + " Probably, incompatible genome version.");
            }
        }
        while( altPos < altBytes.length )
            altBytes[altPos++] = refseq[ refPos++ ];

        return altBytes;
    }
}
