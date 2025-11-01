package ru.biosoft.mutationeffect.data.autopvs1;

import java.io.File;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.data.ChrAlias;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.GenePredRecord;
import ru.biosoft.mutationeffect.data.Transcript;

//Gene annotation from original autopvs1 program
public class GenesAutoPVS1Orig extends Data {

	public File fileName;
	public List<Transcript> transcripts = new ArrayList<>();
	public Map<String, Transcript> byTranscriptId = new HashMap<>();
	public Map<String, List<Transcript>> byGene = new HashMap<>();
	
	AppContext context;
	
	public void init(AppContext appContext) {
		this.context = appContext;
		String fileName = appContext.config.dataFolderConfig.get("genes_autopvs1");
		this.fileName = new File(appContext.config.dataFolder, fileName);
	}

	
	@Override
	public void load() throws Exception {
		List<GenePredRecord> records = GenePredRecord.readGenePredFile(fileName);
		transcripts = new ArrayList<>();
		for(GenePredRecord rec : records)
		{
			Transcript t = Transcript.fromGenePred(rec);
			transcripts.add(t);
		
		}
		transcripts = convertChrNames(transcripts);
		
		for (Transcript t : transcripts) {
			byTranscriptId.put(t.name, t);
			byTranscriptId.put(t.getFullName(), t);
			byGene.computeIfAbsent(t.gene, k -> new ArrayList<>()).add(t);
		}
	}
	

	private List<Transcript> convertChrNames(List<Transcript> ts) throws Exception
	{
		ChrAlias naming = Data.getData(ChrAlias.class, context);
		String originalChrDatabase = "ucsc";
		if(naming.getMainDatabase().equals(originalChrDatabase))
			return ts;
		Map<String, String> matching = naming.getMatching(originalChrDatabase, naming.getMainDatabase());
		List<Transcript> res = new ArrayList<>();
		Set<String> missingChrs = new HashSet<>();
		for(Transcript t : ts)
		{
			String newChr = matching.get(t.chrom);
			if(newChr == null)
			{
				missingChrs.add(t.chrom);
				continue;
			}
			t.chrom = newChr;
			res.add(t);
		}
		
		for(String chr : missingChrs)
			context.getLogger().warning("Can not convert " + originalChrDatabase + " chromosome '" + chr + "' to " + naming.getMainDatabase() + ", will be skipped");

		return res;
	}

}
