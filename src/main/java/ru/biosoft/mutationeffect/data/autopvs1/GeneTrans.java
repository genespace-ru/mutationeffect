package ru.biosoft.mutationeffect.data.autopvs1;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.util.HashMap;
import java.util.Map;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.data.Data;

//This file gives one main transcript per gene
//Странный источник соответствия ген-транскрипт??? откуда от получен?
/*
To annotate the transcript, we first retrieved the most prevalent
transcripts used in ClinVar (Landrum et al., 2018). The ClinVar 20200106 release was
used throughout this study. If no result was found in ClinVar, we retrieved transcripts
from RefSeqGene/the Locus Reference Genomic collaborations
(https://www.lrg-sequence.org). If both retrievals were unsuccessful, we used the
longest available transcript in the Reference Sequence (RefSeq) database (O'Leary et
al., 2016).
	 */
public class GeneTrans extends Data {
	File file;
	public void init(AppContext appContext) throws Exception
	{
		String fileName = appContext.config.dataFolderConfig.get("genetrans_autopvs1");
		this.file = new File(appContext.config.dataFolder, fileName);
	}

	public Map<String, String> gene2Trans = new HashMap<>();
	public Map<String, String> trans2Gene = new HashMap<>();
	public void load() throws IOException
	{
		BufferedReader reader = new BufferedReader(new FileReader(file));
		String line;
		while((line = reader.readLine()) != null)
		{
			String[] parts = line.split("\t");
			String gene = parts[0];
			String transcript = parts[1];
			trans2Gene.put(transcript, gene);
			gene2Trans.put(gene, transcript);
		}
		reader.close();	
	}

}
